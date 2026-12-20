/* HostCell kit: header dialogs. Source of truth: Clonalyzer-2, see DESIGN.md.
 * [data-hc-dialog="id"] opens that <dialog>, closing the one it sits in; [data-hc-close] closes.
 */
document.addEventListener("click", event => {
    const open = event.target.closest("[data-hc-dialog]");
    if (open || event.target.closest("[data-hc-close]")) event.target.closest("dialog")?.close();
    if (open) {
        const dialog = document.getElementById(open.dataset.hcDialog);
        dialog.showModal();
        dialog.querySelector(".md-modal-body").scrollTop = 0;
    }
    // The backdrop belongs to the dialog element itself; its content sits in child elements.
    else if (event.target.matches("dialog.intro-modal")) event.target.close();
});
