/* Keep header help in sync with the existing language controls. */
(() => {
 const update = () => {
  const lang = document.querySelector('#lang-en') ? (document.querySelector('#lang-en').getAttribute('aria-selected') === 'true' ? 'en' : 'es') : document.documentElement.lang.slice(0,2);
  document.querySelectorAll('[data-hc-lang]').forEach(el => {el.hidden = el.dataset.hcLang !== lang;});
  document.querySelectorAll('[data-hc-dialog="hc-about"]').forEach(el => {el.textContent = lang === 'es' ? 'Qué es' : 'About';});
  document.querySelectorAll('[data-hc-dialog="hc-how"]').forEach(el => {el.textContent = lang === 'es' ? 'Cómo funciona' : 'How it works';});
 };
 const observer = new MutationObserver(update);
 observer.observe(document.documentElement, {attributes:true,attributeFilter:['lang']});
 document.querySelectorAll('#lang-es,#lang-en').forEach(el => observer.observe(el,{attributes:true,attributeFilter:['aria-selected']}));
 update();
})();
