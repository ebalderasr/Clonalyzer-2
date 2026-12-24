/* Keep header help in sync with the existing language controls. */
(() => {
 const update = () => {
  const lang = document.querySelector('#lang-en') ? (document.querySelector('#lang-en').getAttribute('aria-selected') === 'true' ? 'en' : 'es') : document.documentElement.lang.slice(0,2);
  const subtitles = {
   CellSplit: {es: 'Conteo y pase celular', en: 'Cell passaging'},
   PulseGrowth: {es: 'Cinética de cultivo', en: 'Culture kinetics'},
   MolarPrep: {es: 'Preparación de soluciones', en: 'Solution preparation'},
   DiluteIt: {es: 'Cálculos de dilución', en: 'Dilution planning'},
   'Kinetic Drive': {es: 'Cinética de cultivo', en: 'Culture kinetics'}
  };
  const name = document.querySelector('.hc-header h1')?.textContent.trim();
  const subtitle = document.querySelector('.brand-subtitle');
  if (subtitle && subtitles[name]?.[lang]) subtitle.textContent = subtitles[name][lang];
  const toggle = document.getElementById('langBtn');
  if (toggle) {
   const label = lang === 'es' ? 'Cambiar a inglés' : 'Switch to Spanish';
   toggle.setAttribute('aria-label', label);
   toggle.title = label;
  }
  document.querySelectorAll('[data-hc-lang]').forEach(el => {el.hidden = el.dataset.hcLang !== lang;});
  document.querySelectorAll('[data-hc-dialog="hc-about"]').forEach(el => {el.textContent = lang === 'es' ? 'Acerca de' : 'About';});
  document.querySelectorAll('[data-hc-dialog="hc-how"]').forEach(el => {el.textContent = lang === 'es' ? 'Cómo funciona' : 'How it works';});
 };
 const observer = new MutationObserver(update);
 observer.observe(document.documentElement, {attributes:true,attributeFilter:['lang']});
 document.querySelectorAll('#lang-es,#lang-en').forEach(el => observer.observe(el,{attributes:true,attributeFilter:['aria-selected']}));
 update();
})();
