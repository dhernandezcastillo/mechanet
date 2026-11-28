// Filter the cards of a reference page as you type (pages with an #mn-filter box only).
document.addEventListener("DOMContentLoaded", function () {
  var box = document.getElementById("mn-filter");
  if (!box) return;
  var cards = Array.prototype.slice.call(document.querySelectorAll(".mn-setting"));
  var count = document.getElementById("mn-filter-count");
  function apply() {
    var q = box.value.trim().toLowerCase();
    var shown = 0;
    cards.forEach(function (card) {
      var hit = !q || card.textContent.toLowerCase().indexOf(q) !== -1;
      card.style.display = hit ? "" : "none";
      if (hit) shown += 1;
    });
    if (count) count.textContent = q ? shown + " of " + cards.length : cards.length + " entries";
  }
  box.addEventListener("input", apply);
  apply();
});
