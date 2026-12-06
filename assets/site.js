(() => {
  const contents = document.querySelector('.toc details');
  if (contents && window.matchMedia('(max-width: 760px)').matches) contents.open = false;
  const links = [...document.querySelectorAll('.toc a[href^="#"]')];
  const targets = links.map(a => document.getElementById(a.hash.slice(1))).filter(Boolean);
  if ('IntersectionObserver' in window) {
    const observer = new IntersectionObserver(entries => {
      const visible = entries.filter(e => e.isIntersecting).sort((a,b) => a.boundingClientRect.top - b.boundingClientRect.top);
      if (!visible.length) return;
      links.forEach(a => a.removeAttribute('aria-current'));
      const active = links.find(a => a.hash === '#' + visible[0].target.id);
      if (active) active.setAttribute('aria-current', 'true');
    }, {rootMargin: '-5% 0px -65% 0px', threshold: 0});
    targets.forEach(t => observer.observe(t));
  }
})();
