// Zensical renders these controls as labels for hidden inputs.
const names = { __drawer: "Open navigation", __search: "Search" };
for (const label of document.querySelectorAll(".md-header label[for]")) {
  const name = names[label.htmlFor] ?? label.title;
  if (!name) continue;
  label.tabIndex = 0;
  label.setAttribute("role", "button");
  label.setAttribute("aria-label", name);
  label.addEventListener("keydown", (event) => {
    if (event.key !== "Enter" && event.key !== " ") return;
    event.preventDefault();
    event.stopPropagation();
    if (event.repeat) return;
    if (label.htmlFor === "__drawer") {
      label.control.click();
    } else {
      label.click();
    }
  });
}
