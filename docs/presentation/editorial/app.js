(() => {
  // 1. Scroll reveals for [data-reveal] elements + staggered child rows
  const revealEls = document.querySelectorAll('[data-reveal]');
  if ('IntersectionObserver' in window) {
    const io = new IntersectionObserver((entries) => {
      entries.forEach((entry) => {
        if (entry.isIntersecting) {
          entry.target.classList.add('is-in');
          io.unobserve(entry.target);
        }
      });
    }, { threshold: 0.08 });
    revealEls.forEach((el) => io.observe(el));
  } else {
    revealEls.forEach((el) => el.classList.add('is-in'));
  }

  // Scroll-linked subtle parallax & reveal transforms (respects reduced motion)
  const reduceMotion = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
  const videos = document.querySelectorAll('video');
  if (reduceMotion) {
    videos.forEach((v) => v.pause());
  } else {
    const scrollItems = document.querySelectorAll('.intro-plate-main img, .stats-plate img, .hero-photo, .proof-col, .ledger-row, .step-row, .footer-col');
    const onScroll = () => {
      const vh = window.innerHeight || 900;
      scrollItems.forEach((el, idx) => {
        const rect = el.getBoundingClientRect();
        const progress = (vh - rect.top) / (vh + rect.height);
        const clamped = Math.max(0, Math.min(1, progress));
        if (el.tagName === 'IMG') {
          const shift = (clamped - 0.5) * 26;
          el.style.transform = `translateY(${shift.toFixed(1)}px) scale(1.06)`;
        } else {
          const shift = (1 - clamped) * (10 + (idx % 3) * 4);
          el.style.transform = `translateY(${shift.toFixed(1)}px)`;
        }
      });
    };
    window.addEventListener('scroll', onScroll, { passive: true });
    onScroll();
  }

  // 2. Cropped C1 Audit Table ([data-ui])
  const c1Tables = {
    dev: {
      headers: ['Contrast', 'Δ MAE (95% CI)', 'Holm p', 'Outcome'],
      rows: [
        ['M2 species vs. M1 clinical', '+0.0106 (−0.0008, +0.0247)', '0.296', 'No significant gain'],
        ['M3 pathways vs. M1 clinical', '+0.0086 (−0.0044, +0.0235)', '0.753', 'No significant gain'],
        ['M4 multi-omic vs. M1 clinical', '+0.0059 (−0.0092, +0.0215)', '0.908', 'No significant gain'],
        ['M5 trajectory vs. M1_traj', '−0.0039 (−0.0154, +0.0068)', '0.908', 'No significant gain'],
        ['M1 clinical vs. LAD AR(1)', '−0.0133 (−0.0283, −0.0021)', '0.008', 'Clinical worse than line'],
        ['M1 clinical vs. LAD AR(1)+h', '−0.0180 (−0.0350, −0.0045)', '0.008', 'Clinical worse than line'],
      ],
      note: 'Confirmatory contrasts on 286 IBD development pairs. Positive Δ MAE favors the candidate; none of M2–M5 beat M1 after Holm correction.'
    },
    test: {
      headers: ['Locked Test Model (Post Hoc)', 'Test MAE (95% CI)', 'Dev MAE', 'MDE / Note'],
      rows: [
        ['M1 clinical', '0.1943 (0.1253, 0.2671)', '0.2748', 'All 5 models within 0.004'],
        ['LAD AR(1)+horizon', '0.1962 (0.1292, 0.2648)', '0.2569', 'Best dev benchmark line'],
        ['Persistence', '0.1966 (0.1255, 0.2734)', '0.2662', 'Zero-change reference'],
        ['M2 taxonomy', '0.1970 (0.1270, 0.2709)', '0.2643', '−0.0027 vs M1 (MDE 0.0379)'],
        ['LAD AR(1)', '0.1980 (0.1321, 0.2682)', '0.2615', 'M1 vs AR(1) +0.0038 (p=0.141)'],
      ],
      note: 'Post-hoc evaluation on 13 IBD test participants (55 pairs). MDE (0.032–0.046) exceeds dev effects, so small/moderate benefits cannot be excluded.'
    },
    subtypes: {
      headers: ['Within-Group Model (Table 5)', 'CD (178 pairs)', 'UC (108 pairs)', 'nonIBD (85 pairs)'],
      rows: [
        ['Persistence', '0.231', '0.324', '0.277'],
        ['LAD AR(1)+horizon', '0.225', '0.318', '0.394'],
        ['M1 clinical', '0.230', '0.320', '0.330'],
        ['M2 taxonomy', '0.230', '0.333', '0.314'],
        ['M3 pathways', '0.234', '0.339', '0.325'],
        ['M4 multi-omic', '0.230', '0.334', '0.305'],
      ],
      note: 'Post-hoc exploratory models trained within each diagnosis group (dev only). Zero of 18 microbiome contrasts passed Holm correction (smallest p = 0.144).'
    }
  };

  const c1Host = document.getElementById('c1TableHost');
  const c1Footnote = document.getElementById('c1Footnote');
  function renderC1Table(key) {
    const spec = c1Tables[key];
    let html = '<table><thead><tr>';
    spec.headers.forEach((h) => { html += `<th>${h}</th>`; });
    html += '</tr></thead><tbody>';
    spec.rows.forEach((row, idx) => {
      const cls = (key === 'test' && idx === 1) || (key === 'subtypes' && idx === 1) ? ' class="is-best"' : '';
      html += `<tr${cls}>`;
      row.forEach((cell) => { html += `<td>${cell}</td>`; });
      html += '</tr>';
    });
    html += '</tbody></table>';
    c1Host.innerHTML = html;
    c1Footnote.textContent = spec.note;
  }
  renderC1Table('dev');

  document.querySelectorAll('[data-c1tab]').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('[data-c1tab]').forEach((b) => {
        b.classList.remove('is-active');
        b.setAttribute('aria-selected', 'false');
      });
      btn.classList.add('is-active');
      btn.setAttribute('aria-selected', 'true');
      renderC1Table(btn.dataset.c1tab);
    });
  });

  // 3. Showcase C2 Biological Robustness Tabs
  const c2States = {
    primary: {
      img: 'assets/prochlorococcus-sem.png',
      alt: 'Scanning electron micrograph of bacterial cells showing microbial morphology',
      desc: 'Across 318 IBD visits (118 species, 361 pathways, 7 guilds), only Ruminococcus bicirculans passed FDR 0.05 (beta = -0.086, q = 0.035). Zero pathways passed, so stratified attribution was not run.'
    },
    stress: {
      img: 'assets/staphylococcus-aureus-01.jpg',
      alt: 'Scanning electron micrograph of clustered coccoid bacteria',
      desc: 'Method-sensitive: survives FC floor (beta = -0.083, FDR 0.031), but fails FDR under 1e-5 pseudocount, non-CLR log10, 10 of 56 leave-one-out drops (max FDR 0.146), and 99 of 100 half-samples.'
    },
    test: {
      img: 'assets/large-intestine-248-21-mouse-embedded-in.jpg',
      alt: 'Micrograph of intestinal epithelial cells embedded in Epon resin',
      desc: 'On the 13 post-hoc test participants (within-participant estimator), R. bicirculans kept its negative direction but shrank near zero (-0.0035). Exploratory CD and UC slopes were uncorrelated (r = -0.206).'
    }
  };
  const showcaseImg = document.getElementById('showcaseImg');
  const c2Desc = document.getElementById('c2Desc');
  document.querySelectorAll('[data-c2tab]').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('[data-c2tab]').forEach((b) => {
        b.classList.remove('is-active');
        b.setAttribute('aria-selected', 'false');
      });
      btn.classList.add('is-active');
      btn.setAttribute('aria-selected', 'true');
      const st = c2States[btn.dataset.c2tab];
      showcaseImg.src = st.img;
      showcaseImg.alt = st.alt;
      showcaseImg.style.objectPosition = btn.dataset.c2tab === 'stress' ? 'center top' : 'center center';
      c2Desc.textContent = st.desc;
    });
  });

  // 4. Live U0 Conformal Forecast Simulator (THE ONE LIVE THING)
  const fcInput = document.getElementById('fcInput');
  const daysInput = document.getElementById('daysInput');
  const fcReadout = document.getElementById('fcReadout');
  const daysReadout = document.getElementById('daysReadout');
  const simInterval = document.getElementById('simInterval');
  const simPoint = document.getElementById('simPoint');
  const simNumbers = document.getElementById('simNumbers');
  const simVerdict = document.getElementById('simVerdict');

  function updateSimulator() {
    const fc0 = Number(fcInput.value);
    const days = Number(daysInput.value);
    fcReadout.textContent = `${fc0} µg/g`;
    daysReadout.textContent = `${days} days`;

    const lfc0 = Math.log10(fc0 + 1);
    const ldays = Math.log1p(days);
    const predLog = 1.0381 + 0.5634 * lfc0 - 0.2238 * ldays + 0.0887 * lfc0 * ldays;
    const hw = 0.932; // half of 1.864 log10 median U0 width
    const loLog = Math.max(0, predLog - hw);
    const hiLog = Math.min(3.5, predLog + hw);

    const predFc = Math.max(0, Math.round(Math.pow(10, predLog) - 1));
    const loFc = Math.max(0, Math.round(Math.pow(10, loLog) - 1));
    const hiFc = Math.round(Math.pow(10, hiLog) - 1);
    const spansBoth = loFc <= 50 && hiFc >= 250;

    const toPct = (v) => Math.max(0, Math.min(100, (v / 3.5) * 100));
    const leftPct = toPct(loLog);
    const widthPct = Math.max(2, toPct(hiLog) - leftPct);
    const ptPct = toPct(predLog);

    simInterval.style.left = `${leftPct.toFixed(1)}%`;
    simInterval.style.width = `${widthPct.toFixed(1)}%`;
    simPoint.style.left = `${ptPct.toFixed(1)}%`;

    simNumbers.textContent = `Point forecast: ${predFc} µg/g — 90% U0 interval: [${loFc}, ${hiFc.toLocaleString()}] µg/g`;
    simVerdict.textContent = spansBoth
      ? 'Spans both 50 and 250 µg/g clinical cutoffs (true for 72.4% of development forecasts).'
      : 'Does not span both thresholds simultaneously under this baseline and horizon.';
  }

  fcInput.addEventListener('input', updateSimulator);
  daysInput.addEventListener('input', updateSimulator);
  updateSimulator();
})();
