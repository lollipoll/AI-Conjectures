const filters = document.querySelector("#filters");
const query = document.querySelector("#query");
const statusFilter = document.querySelector("#status");
const fieldFilter = document.querySelector("#field");
const records = [...document.querySelectorAll("#entries article")];

function filterRecords() {
  const words = query.value.trim().toLowerCase().split(/\s+/);
  let shown = 0;
  for (const record of records) {
    const text = record.textContent.toLowerCase();
    record.hidden = !words.every(word => text.includes(word))
      || Boolean(statusFilter.value && record.dataset.status !== statusFilter.value)
      || Boolean(fieldFilter.value && record.dataset.field !== fieldFilter.value);
    if (!record.hidden) shown++;
  }
  document.querySelector("#count").textContent = shown === records.length
    ? `${shown} conjectures`
    : `${shown} of ${records.length} conjectures`;
  document.querySelector("#empty").hidden = shown !== 0;
}

filters.hidden = false;
filters.addEventListener("input", filterRecords);
document.querySelector("#clear").addEventListener("click", () => {
  query.value = statusFilter.value = fieldFilter.value = "";
  filterRecords();
  query.focus();
});
