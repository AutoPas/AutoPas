/* Workaround for sphinx-book-theme 1.4 + pydata-sphinx-theme 0.20:
 * sphinx-book-theme.js binds its desktop sidebar-collapse listener via
 * document.querySelector(".primary-toggle"), which hits the hidden #pst-header
 * button instead of the visible .bd-header-article toggle button.
 */
document.addEventListener("DOMContentLoaded", () => {
  const sidebar = document.getElementById("pst-primary-sidebar");
  const articleToggle = document.querySelector(".bd-header-article .primary-toggle");
  if (!sidebar || !articleToggle) {
    return;
  }
  articleToggle.addEventListener(
    "click",
    (event) => {
      if (window.matchMedia("(min-width: 992px)").matches) {
        event.preventDefault();
        event.stopImmediatePropagation();
        sidebar.classList.toggle("pst-sidebar-hidden");
      }
    },
    true
  );
});
