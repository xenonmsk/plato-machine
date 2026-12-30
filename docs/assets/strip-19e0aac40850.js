(() => {
  "use strict";
  const el = document.getElementById("event-strip");
  if (!el) return;
  // S0417_8_7_1.events.json.gz, report.word. Each row has 58 labels.
  // SHA-256 of the ASCII word, no newline
  // ddf6a5d14cfae7cad3c9e22ccaaab2183b44b13f378c7387942a1adfc8b7ef3e
  const word = [
    "3232123132132132132132312131331312132312312312312313212323",
    "3232123132132132132132312131331312132312312312312313212323",
    "3232123132132132132132312131331312132312312312312313212323",
    "3232123132132132132132312131331312132312312312312313212323",
    "3232123132132132132132312131331312132312312312312313212323",
    "3232123132132132132132312131331312132312312312312313212323",
    "3232123132132132132132312131331312132312312312312313212323",
    "3232123132132132132132312131331312132312312312312313212323"
  ].join("");
  if (!/^[123]{464}$/.test(word) || [...word].reverse().join("") !== word) return;
  const find = selector => el.querySelector(selector);
  const get = name => find('[data-es="' + name + '"]');
  const box = find(".es-panel"), graph = find(".es-marks"), range = find("input");
  const label = name => get(name).previousElementSibling.textContent.trim();
  const indexLabel = range.getAttribute("aria-label"), bodyLabel = label("body");
  const lang = document.documentElement.lang;
  const playLabel = get("play").getAttribute("aria-label");
  const pauseLabel = lang === "ru" ? "Пауза" : lang.startsWith("zh") ? "暂停" : "Pause events";
  const rows = Array.from(el.querySelectorAll(".es-track>div"));
  const marks = [], ticks = [];
  const percent = f => (100*f) + "%";
  const prefix = k => String(k).padStart(3,"0");
  const reduced = window.matchMedia("(prefers-reduced-motion: reduce)");
  let running = false, visible = true, timer, index = 14, chunk = -1;
  for (let i=0; i<29; i++) {
    const m = document.createElement("i");
    m.style.left = percent((i+.5)/29);
    marks.push(m);
    graph.append(m);
    if (i%7 === 0) {
      const tick = document.createElement("b");
      tick.style.left = m.style.left;
      graph.append(tick);
      ticks.push(tick);
    }
  }
  rows.forEach((row, n) => {
    const ns = "http://www.w3.org/2000/svg";
    const svg = document.createElementNS(ns, "svg"), bars = document.createElementNS(ns, "path");
    svg.setAttribute("viewBox", "0 0 232 16");
    svg.setAttribute("preserveAspectRatio", "none");
    let path = "";
    for (let i=0; i<232; i++) {
      const y = 1 + 5*(Number(word[n*232+i])-1);
      path += "M" + (i+.12) + " " + y + "h.76v4h-.76Z";
    }
    bars.setAttribute("d", path);
    svg.append(bars);
    row.append(svg);
  });
  // Mark the return partner on the opposite half-strip at event 465−i.
  const mirror = document.createElement("span");
  mirror.dataset.mirror = "";
  mirror.style.cssText = "position:absolute;top:0;bottom:0;width:2px;background:#626d78;pointer-events:none";
  function draw(i) {
    index = Math.max(0, Math.min(463, i));
    const start = Math.floor(index/29)*29;
    if (start !== chunk) {
      chunk = start;
      marks.forEach((m,j) => m.style.top=percent((Number(word[chunk+j])-.5)/3));
      ticks.forEach((tick,j) => tick.textContent=String(chunk+7*j+1));
    }
    const local = index-chunk;
    marks.forEach((m,j) => m.classList.toggle("es-now", j === local));
    graph.style.setProperty("--epos", marks[local].style.left);
    rows.forEach((row,n) => {
      row.classList.toggle("es-current", n === Math.floor(index/232));
      row.style.setProperty("--echunk", percent((chunk%232)/232));
      row.style.setProperty("--etick", "calc(" + percent((index%232+.5)/232) + " - 1px)");
    });
    const partner = 463-index;
    const otherRow = rows[Math.floor(partner/232)];
    if (mirror.parentNode !== otherRow) otherRow.append(mirror);
    mirror.style.left = "calc("+percent((partner%232+.5)/232)+" - 1px)";
    get("index").textContent = prefix(index+1);
    get("body").textContent = word[index];
    get("mirror").textContent = prefix(464-index);
    range.value = String(index+1);
    range.style.setProperty("--efill", percent(index/463));
    range.setAttribute("aria-valuetext", indexLabel+" "+(index+1)+" / 464, "+bodyLabel+" "+word[index]);
  }
  function schedule() {
    clearTimeout(timer);
    if (running && visible && !document.hidden) {
      timer = setTimeout(() => {
        if (!running || !visible || document.hidden) return;
        draw((index+1)%464);
        schedule();
      }, 320);
    }
  }
  function play(value) {
    running = value;
    get("play").setAttribute("aria-label", running ? pauseLabel : playLabel);
    get("play-icon").style.display = running ? "none" : "";
    get("pause-icon").style.display = running ? "" : "none";
    schedule();
  }
  function select(i) {
    play(false);
    draw(i);
  }
  function pick(node, count, offset) {
    node.addEventListener("click", event => {
      const bounds = node.getBoundingClientRect();
      if (!bounds.width) return;
      const x = Math.floor(count*(event.clientX - bounds.left)/bounds.width);
      select(offset()+Math.max(0, Math.min(count-1, x)));
    });
  }
  pick(graph, 29, () => chunk);
  rows.forEach((row, n) => pick(row, 232, () => n*232));
  range.addEventListener("input", () => select(Number(range.value)-1));
  range.addEventListener("pointerdown", () => play(false));
  get("play").addEventListener("click", () => play(!running));
  get("prev").addEventListener("click", () => select((index+463)%464));
  get("next").addEventListener("click", () => select((index+1)%464));
  find(".es-jump").addEventListener("click", () => select(463-index));
  document.addEventListener("visibilitychange", schedule);
  const motionChanged = () => { if (reduced.matches) play(false); };
  if (reduced.addEventListener) reduced.addEventListener("change", motionChanged);
  else if (reduced.addListener) reduced.addListener(motionChanged);
  draw(index);
  box.hidden = false;
  if ("IntersectionObserver" in window) {
    visible = false;
    new IntersectionObserver(([entry]) => {
      visible = entry.isIntersecting && entry.intersectionRatio >= 0.1;
      schedule();
    }, {threshold: 0.1}).observe(box);
    play(!reduced.matches);
  }
})();
