"""Build the public reader and keep the GitHub index in step with catalog.json."""

import argparse
import json
from html import escape
from pathlib import Path
import posixpath
import re
import shutil
from string import Template
from urllib.parse import quote, unquote, urlsplit, urlunsplit

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "_site"
REPO = "https://github.com/lollipoll/AI-Conjectures"
ASSETS = ROOT / "site"
ENTRY_QUESTIONS = (
    "What exactly is the claim?",
    "Who could use the answer?",
    "What could a stranger do today to test it?",
)


def load_catalog():
    entries = json.loads((ROOT / "catalog.json").read_text())
    seen = {key: set() for key in ("id", "directory", "issue")}
    for entry in entries:
        local_only = entry.get("local_only") is True
        if local_only and "issue" in entry:
            raise ValueError(f"Local-only entry {entry['id']} specifies a public issue")
        for key, values in seen.items():
            if local_only and key == "issue":
                continue
            if entry[key] in values:
                raise ValueError(f"Duplicate {key}: {entry[key]}")
            values.add(entry[key])
        if not re.fullmatch(r"AC-[0-9]{3,}", entry["id"]):
            raise ValueError(f"Invalid ID: {entry['id']}")
        if not re.fullmatch(r"[a-z0-9][a-z0-9_-]*", entry["directory"]):
            raise ValueError(f"Invalid problem directory: {entry['directory']}")
        if not local_only and (not isinstance(entry["issue"], int) or entry["issue"] < 1):
            raise ValueError(f"Missing public issue for {entry['id']}")
        for key in ("title", "field", "status", "review", "summary", "next"):
            if not entry[key].strip():
                raise ValueError(f"Missing {key} for {entry['id']}")
        if not (ROOT / entry["directory"] / "README.md").is_file():
            raise ValueError(f"Missing research record for {entry['id']}")
    return sorted(entries, key=lambda entry: int(entry["id"][3:]))


def sync_readme(entries, update):
    path = ROOT / "README.md"
    before = path.read_text()
    start = "<!-- catalog:start -->"
    end = "<!-- catalog:end -->"
    if before.count(start) != 1 or before.count(end) != 1:
        raise ValueError("README must contain one catalog section")
    rows = ["| ID | Question | Research status | Review | Join in |", "| --- | --- | --- | --- | --- |"]
    for e in entries:
        review = f"[{e['review']}]({e['review_url']})" if "review_url" in e else e["review"]
        thread = "Local only" if e.get("local_only") is True else f"[Thread #{e['issue']}]({REPO}/issues/{e['issue']})"
        rows.append(f"| {e['id']} | [{e['title']}]({e['directory']}/README.md) | "
                    f"{e['status']} | {review} | {thread} |")
    prefix, tail = before.split(start)
    _, suffix = tail.split(end)
    after = prefix + start + "\n\n" + "\n".join(rows) + "\n\n" + end + suffix
    if before != after:
        if not update:
            raise ValueError("Refresh the README table with --update-index")
        path.write_text(after)


def documents(entries):
    pages = {
        Path("CONTRIBUTING.md"): (Path("contribute/index.html"), None),
        Path("LICENSE.md"): (Path("licenses/index.html"), None),
    }
    for entry in entries:
        folder = ROOT / entry["directory"]
        for source in sorted(folder.rglob("*.md")):
            relative = source.relative_to(folder)
            if relative.name == "README.md":
                relative = relative.with_name("index.html")
            else:
                relative = relative.with_suffix(".html")
            target = Path("problems") / entry["id"] / relative
            if target in {page for page, _ in pages.values()}:
                raise ValueError(f"Duplicate website path: {target}")
            pages[source.relative_to(ROOT)] = (target, entry)
    return pages


def local_url(target, source, output, pages):
    url = urlsplit(target)
    if url.scheme or url.netloc or not url.path:
        return target
    local = (ROOT / source.parent / unquote(url.path)).resolve().relative_to(ROOT)
    if not (ROOT / local).is_file():
        raise ValueError(f"Broken local link in {source}: {target}")
    if local in pages:
        path = posixpath.relpath(pages[local][0], output.parent)
    elif local == Path("README.md"):
        path = posixpath.relpath("index.html", output.parent)
    else:
        path = f"{REPO}/blob/main/{quote(local.as_posix())}"
    return urlunsplit(("", "", path, url.query, url.fragment))


def check_entry_questions(source, tokens):
    answers = {}
    active = None
    for i, token in enumerate(tokens):
        if token.type == "heading_open" and token.level == 0 and token.tag in ("h1", "h2"):
            title = tokens[i + 1].content
            active = title if token.tag == "h2" and title in ENTRY_QUESTIONS else None
            if active:
                if active in answers:
                    raise ValueError(f"{source}: repeated question '{active}'")
                answers[active] = False
        elif active and token.type in ("inline", "code_block", "fence"):
            if tokens[i - 1].type != "heading_open":
                content = re.sub(r"<!--.*?-->", "", token.content, flags=re.DOTALL)
                if content.strip():
                    answers[active] = True
    for question in ENTRY_QUESTIONS:
        if question not in answers:
            raise ValueError(f"{source}: missing heading '## {question}'")
        if not answers[question]:
            raise ValueError(f"{source}: missing answer under '## {question}'")


def render_note(source, output, pages, md):
    tokens = md.parse((ROOT / source).read_text())
    entry = pages[source][1]
    if entry and source == Path(entry["directory"]) / "README.md":
        check_entry_questions(source, tokens)
    for token in tokens:
        for inline in token.children or ():
            for field in ("href", "src"):
                value = inline.attrGet(field)
                if value:
                    inline.attrSet(field, local_url(value, source, output, pages))
    title = next((tokens[i+1].content for i, t in enumerate(tokens)
                  if t.type == "heading_open" and t.tag == "h1"), source.stem)
    html = md.renderer.render(tokens, md.options, {})
    html = html.replace("<table>", '<div class="table-scroll"><table>').replace("</table>", "</table></div>")
    return title, html


def layout(output, title, description, content):
    base = posixpath.relpath(".", output.parent)
    html = Template((ASSETS / "layout.html").read_text()).substitute(
        base=base, repo=REPO, title=escape(title), description=escape(description), content=content)
    target = OUT / output
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(html)


def meta(entry):
    return (f'<span class="id">{escape(entry["id"])}</span> '
            f'<span>{escape(entry["field"])}</span> <span class="status">{escape(entry["status"])}</span>')


def render_catalog(entries):
    cards = []
    for e in entries:
        cards.append(
            f'<article data-field="{escape(e["field"])}" data-status="{escape(e["status"])}">'
            f'<div class="meta">{meta(e)}</div>'
            f'<h3><a href="problems/{e["id"]}/index.html">{escape(e["title"])}</a></h3>'
            f'<p>{escape(e["summary"])}</p>'
            f'<a href="{REPO}/issues/{e["issue"]}">Join the thread</a></article>')
    feature = ""
    if any(e["id"] == "AC-002" for e in entries):
        feature = ('<a class="feature" href="problems/AC-002/index.html">'
                   '<div class="figure" aria-hidden="true"><div><span>Four paths</span>'
                   '<pre>11111.#\n22..111\n.222222\n33...33\n#33333.\n444..##\n#.44444</pre></div>'
                   '<div><span>No path</span><pre>##X####\n##X###.\n###X###\n#.#X#.#\n###X###\n.###X##\n####X##</pre>'
                   '</div></div><strong>See the proof in two pore maps →</strong></a>')
    def options(key):
        return "".join(f'<option>{escape(value)}</option>' for value in sorted({e[key] for e in entries}))
    catalog = Template((ASSETS / "catalog.html").read_text()).substitute(
        repo=REPO, feature=feature, fields=options("field"), statuses=options("status"),
        count=f"{len(entries)} conjectures", cards="\n".join(cards))
    layout(Path("index.html"), "AI Conjectures · Research catalog",
           "Browse research questions in mathematics and science and contribute evidence or proofs.", catalog)


def build_site(entries):
    from markdown_it import MarkdownIt

    md = MarkdownIt("commonmark", {"html": False}).enable("table")
    public_entries = [entry for entry in entries if entry.get("local_only") is not True]
    pages = documents(entries)
    for source, (output, entry) in pages.items():
        title, note = render_note(source, output, pages, md)
        if entry and entry.get("local_only") is True:
            continue
        home = posixpath.relpath("index.html", output.parent)
        nav = f'<a href="{home}">← Catalog</a>'
        description = title
        next_step = ""
        if entry:
            number = entry["issue"]
            record_path = pages[Path(entry["directory"]) / "README.md"][0]
            if output != record_path:
                parent = posixpath.relpath(record_path, output.parent)
                nav += f' · <a href="{parent}">{entry["id"]} research record</a>'
            review = escape(entry["review"])
            if "review_url" in entry:
                review = f'<a href="{escape(entry["review_url"])}">{review}</a>'
            nav += (f'<div class="meta">{meta(entry)} <span>{review}</span> '
                    f'<a href="{REPO}/issues/{number}">Join the thread</a></div>')
            if output == record_path:
                next_step = ('<section class="next"><h2>Work on this conjecture</h2>'
                             f'<p>{escape(entry["next"])}</p>'
                             f'<a class="button" href="{REPO}/issues/{number}">Join the thread</a></section>')
            description = entry["summary"]
        layout(output, title + " · AI Conjectures", description,
               f'<article class="record">{nav}{note}{next_step}</article>')
    render_catalog(public_entries)
    (OUT / "assets").mkdir(exist_ok=True)
    for name in ("filter.js", "style.css"):
        shutil.copyfile(ASSETS / name, OUT / "assets" / name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--update-index", action="store_true", help="Update the GitHub README table")
    args = parser.parse_args()
    records = load_catalog()
    sync_readme(records, args.update_index)
    if not args.update_index:
        build_site(records)
        print(f"Validated {len(records)} records and built the public catalog.")
