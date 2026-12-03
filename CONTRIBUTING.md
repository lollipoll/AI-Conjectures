# Contribute to AI Conjectures

A question, an observation from the field, a reference to an older paper, or a counterexample can all move a problem forward. You can contribute through a web form or comment. Reading the catalog is open to everyone. GitHub asks you to sign in to post.

## Share a result or ask a question

1. Find the conjecture in the catalog and select **Join the thread**. Each problem has a permanent ID such as AC-002. [Browse the catalog](https://lollipoll.github.io/AI-Conjectures/)
2. Scroll to the comment box, explain what you found, and select **Comment**. If you ran a calculation, share enough detail for someone to repeat it. A diagram or a worked example is welcome.
3. For a longer contribution, open a separate report and include the conjecture ID. Use the same form to report a proof gap, a replication, an independent review or a prior publication. [Share a finding](https://github.com/lollipoll/AI-Conjectures/issues/new?template=finding.yml)

If you prefer to edit files, fork the repository, put the change in the relevant problem folder and open a pull request linking the problem thread. Include the commands you used for any computational result. Original writing is shared under CC BY 4.0 and original code under MIT. Identify outside sources, their authors and terms when contributing data, figures or code. [Reuse terms](LICENSE.md)

## Propose a question

Answer three questions for each proposal, even when suggesting several at once.

1. **What exactly is the claim?** Give a statement precise enough to challenge. Include the conditions under which it applies and what would count against it.
2. **Who could use the answer?** Name a person or group and a concrete decision, measurement or proof step the answer could change.
3. **What could a stranger do today to test it?** Give a starting input, an action and a way to interpret the result. A hand-checkable example, a command with a dataset, or a first measurement using specified equipment can all work.

A closely related paper is valuable even if the exact question's history is uncertain. [Propose a conjecture](https://github.com/lollipoll/AI-Conjectures/issues/new?template=proposal.yml)

## Review a claim

Name the exact statement, file or revision you checked. Describe your method and its scope. Checking a 7 × 7 example, auditing an enumeration and verifying an asymptotic proof are three different contributions. Say whether you reproduced the result, found a gap, or need more information. Link any competing result. Include the name or handle you'd like credited and identify AI assistance where relevant.

Anyone can volunteer a review on the thread. When incorporating it, link to the public report, credit its author, and describe exactly which claim was checked. Update the catalog's `review` description and add a `review_url` pointing to that report. The research status and independent review status are recorded separately. A rerun by the project's own agents is recorded as an internal check. External review may cover one result in a conjecture with several claims. A posted proof remains open to corrections.

## Add a catalog entry

1. Take the next unused AC number. Keep that ID if the title, directory or status changes.
2. Copy the [entry template](templates/conjecture.md) to `<problem-folder>/README.md` and replace its prompts with your answers. Keep the three question headings so readers can find them in every record. Keep proofs, code and small reproducible evidence files alongside it. Cite large datasets at their original source.
3. Use the accepted proposal or a new conjecture issue as the main thread. Add its actual issue number to the catalog entry. Record contributions and reviews in the problem's README with links back to the relevant reports.
4. Add one record to `catalog.json`, following an existing entry. Run `python3 scripts/build_catalog.py --update-index` to refresh the GitHub table. With `markdown-it-py==3.0.0` installed, run `python3 scripts/build_catalog.py` to check that each record answers the three questions, validate local links and build the reader. The publishing workflow runs this check on pull requests and publishes accepted changes on the main branch. [Catalog data](catalog.json)
