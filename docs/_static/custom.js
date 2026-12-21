/* Workaround for sphinx-book-theme 1.4 + pydata-sphinx-theme 0.20:
 * sphinx-book-theme.js binds its desktop sidebar-collapse listener and mobile
 * drawer listener via document.querySelector(".primary-toggle"), which hits
 * the hidden #pst-header button instead of the visible .bd-header-article
 * toggle button.
 */
document.addEventListener("DOMContentLoaded", () => {
  const sidebar = document.getElementById("pst-primary-sidebar");
  const articleToggle = document.querySelector(".bd-header-article .primary-toggle");
  const headerToggle = document.querySelector("#pst-header .primary-toggle");
  if (!sidebar || !articleToggle) {
    return;
  }
  articleToggle.addEventListener(
    "click",
    (event) => {
      event.preventDefault();
      event.stopImmediatePropagation();
      if (window.matchMedia("(min-width: 992px)").matches) {
        sidebar.classList.toggle("pst-sidebar-hidden");
      } else if (headerToggle) {
        headerToggle.click();
      }
    },
    true
  );
});
