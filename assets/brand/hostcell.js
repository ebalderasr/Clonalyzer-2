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

// Measure the fixed chrome instead of assuming a height that breaks on mobile or translation.
(() => {
    const root = document.documentElement;
    const header = document.querySelector('body > .hc-header');
    const footer = document.querySelector('body > .sig');
    if (!header || !footer) return;
    root.dataset.hcShell = '';
    const toolbar = document.querySelector('.md-action-bar, .results-toolbar');
    const navigation = document.querySelector('.view-nav');
    const update = () => {
        for (const [name, element] of [['header', header], ['footer', footer]]) {
            const value = `${Math.ceil(element.getBoundingClientRect().height)}px`;
            const key = `--hc-fixed-${name}-height`;
            if (root.style.getPropertyValue(key) !== value) root.style.setProperty(key, value);
        }
        const toolbarHeight = toolbar && getComputedStyle(toolbar).position === 'sticky'
            ? Math.ceil(toolbar.getBoundingClientRect().height) : 0;
        const navHeight = navigation && matchMedia('(max-width: 860px)').matches
            ? Math.ceil(navigation.getBoundingClientRect().height) : 0;
        root.style.setProperty('--hc-sticky-toolbar-height', `${toolbarHeight}px`);
        root.style.setProperty('--hc-sticky-nav-height', `${navHeight}px`);
    };
    const observer = new ResizeObserver(update);
    observer.observe(header);
    observer.observe(footer);
    if (toolbar) observer.observe(toolbar);
    if (navigation) observer.observe(navigation);
    window.addEventListener('resize', update, {passive: true});
    update();
    document.addEventListener('click', event => {
        document.querySelectorAll('[data-hc-apps][open]').forEach(menu => {
            if (!menu.contains(event.target)) menu.open = false;
        });
    });
    document.addEventListener('keydown', event => {
        if (event.key !== 'Escape') return;
        document.querySelectorAll('[data-hc-apps][open]').forEach(menu => {
            menu.open = false;
            menu.querySelector('summary').focus();
        });
        const citation = document.getElementById('sig-citation');
        if (citation && !citation.hidden) {
            citation.hidden = true;
            const button = document.querySelector('[data-sig-cite]');
            button?.setAttribute('aria-expanded', 'false');
            button?.focus();
        }
    });
})();
