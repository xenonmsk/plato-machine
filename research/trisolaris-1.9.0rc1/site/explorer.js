// Offline atlas. Decimal strings remain untouched in the record inspector.
// Only the chart and the preview fields use binary64 approximations.
(() => {
  "use strict";
  const $ = id => document.getElementById(id);
  const points = window.orbitAtlas;
  const labels = {numerical: "Numerical only", certified: "Interval inclusion"};
  const stability = {
    linearly_unstable: "Proved unstable",
    inconclusive: "Inconclusive",
    not_evaluated: "Not evaluated"
  };
  const colors = {numerical: "#a3471c", certified: "#00655d"};
  const pageSize = 8;
  let visible = [], selected, page = 0, field = "parent", marks = [];

  function toggle(id, property, action) {
    const buttons = $(id).querySelectorAll("button");
    buttons.forEach(button => button.addEventListener("click", () => {
      buttons.forEach(b => b.setAttribute("aria-pressed", String(b === button)));
      action(button.dataset[property]);
    }));
  }

  toggle("bodies", "body", index => {
    $("paths").querySelectorAll("img").forEach((img, i) => {
      img.classList.toggle("faint", Number(index) !== 0 && i + 1 !== Number(index));
    });
  });

  const decimal = value => typeof value === "string" &&
    /^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i.test(value) && Number.isFinite(Number(value));
  const positiveIndex = n => Number.isSafeInteger(n) && n > 0;
  function valid(p) {
    return p && typeof p.id === "string" && p.id.trim().length &&
      positiveIndex(p.parent) && positiveIndex(p.m) && positiveIndex(p.ell) &&
      [1,-1].includes(p.sign) && typeof p.block === "string" &&
      typeof p.status === "string" && Object.hasOwn(labels, p.status) && decimal(p.period) && Number(p.period) > 0 &&
      decimal(p.x) && decimal(p.y);
  }

  function issue(message) {
    $("issue").textContent = message;
    $("issue").hidden = false;
  }
  if (!Array.isArray(points)) {
    issue("The atlas data file is unavailable. Keep atlas.js beside this page or open the CSV.");
    return;
  }
  if (!points.length) {
    issue("This edition has no atlas records. See the reference sets below.");
    return;
  }
  if (!points.every(valid) || new Set(points.map(p => p.id)).size !== points.length) {
    issue("The atlas contains an invalid or repeated identifier or a malformed record. Check the source table.");
    return;
  }
  $("explorer").hidden = false;

  const numeric = (a, b) => a - b;
  const unique = array => [...new Set(array)].sort(numeric);
  // Positive periods can differ below binary64 resolution. Compare their
  // decimal orders first, then significands with trailing zeroes removed.
  const keys = new Map(points.map(row => {
    const [mantissa, exponent = "0"] = row.period.toLowerCase().replace(/^\+/, "").split("e");
    const [integer, fraction = ""] = mantissa.split(".");
    const digits = integer + fraction;
    const order = integer.length + Number(exponent) - digits.search(/[1-9]/);
    return [row, [order, digits.replace(/^0+|0+$/g, "")]];
  }));
  function comparePeriods(a, b) {
    const [k, u] = keys.get(a);
    const [j, v] = keys.get(b);
    return k - j || (u < v ? -1 : u > v ? 1 : 0);
  }

  const sign = p => p.sign === 1 ? "+" : "−";
  const preview = (value, places = 7) => String(Number(Number(value).toPrecision(places)));

  const parents = unique(points.map(p => p.parent));
  const enclosed = points.filter(p => p.status === "certified").length;
  $("count").textContent = points.length;
  $("parentCount").textContent = parents.length;
  $("certCount").textContent = enclosed;
  $("blockCount").textContent = new Set(points.map(v=>v.block)).size;
  parents.forEach(id => $("parent").add(new Option("Row " + id, id)));

  function svg(node, type, attrs, text) {
    const child = document.createElementNS("http://www.w3.org/2000/svg", type);
    for (const [key, value] of Object.entries(attrs)) child.setAttribute(key, value);
    if (text !== undefined) child.textContent = text;
    node.append(child);
    return child;
  }

  function triangle(row) {
    const root = $("triangle");
    root.replaceChildren();
    const x = Number(row.x), y = Number(row.y);
    const extent = Math.max(.5, Math.abs(x));
    const scale = Math.min(124 / extent, 105 / Math.max(Math.abs(y), .001));
    const base = y >= 0 ? 125 : 26;
    const vertices = [[150 - .5*scale, base], [150 + .5*scale, base], [150 + x*scale, base - y*scale]];
    svg(root, "polygon", {points: vertices.map(v => v.join(",")).join(" "),
      stroke:"#698286", "stroke-width": 1.2, fill:"#d6e7e2"});
    vertices.forEach(([cx, cy], i) => {
      svg(root, "circle", {cx, cy, r:4.4, fill:["#156395","#b84c13","#007265"][i]});
      const direction = y >= 0 ? 1 : -1;
      const offset = i === 2 ? -9 : 18;
      svg(root, "text", {x:cx,y:cy + offset*direction + (y < 0 ? 7 : 0), "text-anchor":"middle"}, i+1);
    });
    root.setAttribute("aria-label", "Normalized release for " + row.id + ". Third vertex at " +
      preview(x) + ", " + preview(y) + ".");
  }

  function inspect() {
    $("identifier").textContent = selected.id;
    $("status").className = selected.status;
    $("status").textContent = labels[selected.status];
    $("xy").textContent = [selected.x, selected.y].map(n => preview(n,6)).join(", ");
    $("phase").textContent = [selected.m, selected.ell, sign(selected)].join(" / ");
    $("source").textContent = "Row " + selected.parent;
    $("period").textContent = preview(selected.period, 12);
    $("raw").replaceChildren();
    for (const [name, value] of [["x", selected.x], ["y", selected.y],
      ["T⋆",selected.period], ["Syzygy block", selected.block]]) {
      const term = document.createElement("dt");
      const datum = document.createElement("dd");
      term.textContent = name;
      datum.textContent = value || "Unavailable";
      $("raw").append(term,datum);
    }
    const certified = selected.status === "certified";
    $("stability").textContent = certified && Object.hasOwn(stability, selected.stability)
      ? stability[selected.stability] : stability.not_evaluated;
    $("proof-links").hidden = !certified || !/^S[0-9]{4}_[0-9]+_[0-9]+_-?1$/.test(selected.id);
    if ($("proof-links").hidden) $("proof").removeAttribute("href");
    else $("proof").href = "../atlas/proofs/" + selected.id + ".json.gz";
    triangle(selected);
    const index = visible.indexOf(selected);
    $("prev-path").disabled = index <= 0;
    $("next-path").disabled = index + 1 === visible.length;
    $("path-index").textContent = "Record " + (index+1) + " of " + visible.length;
    if (window.showOrbitPath) window.showOrbitPath(selected);
  }

  function choose(row, fromTable = false) {
    selected = row;
    page = Math.floor(visible.indexOf(row)/pageSize);
    render();
    if (fromTable) {
      const button = $("rows").querySelector("tr.active button");
      if (button) button.focus({preventScroll:true});
      const bounds = $("identifier").getBoundingClientRect();
      if (bounds.top < 0 || bounds.bottom > innerHeight) {
        $("identifier").closest("aside").scrollIntoView({block:"nearest"});
      }
    }
  }

  function table() {
    const rows = $("rows");
    rows.replaceChildren();
    const first = page*pageSize, end = Math.min(visible.length, first+pageSize);
    visible.slice(first,end).forEach(row => {
      const tr = rows.insertRow();
      tr.classList.toggle("active",row === selected);
      const button = document.createElement("button");
      button.textContent = row.id;
      button.setAttribute("aria-pressed",String(row === selected));
      button.setAttribute("aria-label","Inspect " + row.id);
      tr.insertCell().append(button);
      for (const value of [row.parent, row.m, row.ell, sign(row), preview(row.period,12)]) {
        tr.insertCell().textContent = value;
      }
      const state = document.createElement("span");
      state.className = row.status;
      state.textContent = state.title = labels[row.status];
      tr.insertCell().append(state);
      tr.addEventListener("click", () => choose(row,true));
    });
    $("matches").textContent = (first+1) + "–" + end + " of " + visible.length + " matching records";
    $("page").textContent = "Page " + (page + 1) + " of " + Math.ceil(visible.length/pageSize);
    $("previous").disabled = page === 0;
    $("next").disabled = end === visible.length;
  }

  function plot() {
    const root = $("chart");
    $("tooltip").hidden = true;
    root.replaceChildren();
    if (!visible.length) return;
    const width = root.clientWidth, height = root.clientHeight;
    if (!width || !height) return;
    root.setAttribute("viewBox","0 0 " + width + " " + height);
    const categories = unique(visible.map(p => p[field]));
    const index = new Map(categories.map((v,i)=>[v,i]));
    const high = visible.reduce((a,b)=>Math.max(a,Number(b.period)),0);
    const target = Math.max(1e-12,high / 5);
    const decade = 10 ** Math.floor(Math.log10(target));
    const step = [1,2,2.5,5,10].find(v => v*decade >= target)*decade;
    const levels = Math.max(1,Math.ceil(high/step));
    const top = 16, bottom = height-52, right = width-10;
    const ticks = Array.from({length:levels+1},(_,i)=>Number((i*step).toPrecision(8)).toString());
    const left = Math.max(38,14+Math.max(...ticks.map(s=>s.length))*8);
    const x = i => left + (right-left)*(i+.5)/categories.length;
    const y = value => bottom - value*(bottom-top)/(levels*step);
    ticks.forEach((tick,i)=>{
      const at = y(i*step);
      svg(root,"line",{x1:left,x2:right,y1:at,y2:at,stroke:i?"#e0e7e5":"#a2b2b3"});
      svg(root,"text",{x:left-9,y:at+4,"text-anchor":"end"},tick);
    });
    const stride = Math.max(1,Math.ceil(categories.length*44/(right-left)));
    categories.forEach((v,i)=>{
      if (i % stride) return;
      const at = Math.min(right-11,Math.max(left+9,x(i)));
      svg(root,"text",{x:at,y:bottom+20,"text-anchor":"middle"},v);
    });
    const axis = field === "m" ? "Shooting nodes m" : "Parent row";
    svg(root,"text",{x:(left+right)/2,y:height-6,"text-anchor":"middle",class:"axis-title"},
      axis + " · equal spacing");
    marks = visible.map(p=>({row:p, x:x(index.get(p[field])), y:y(Number(p.period))}));
    const active = marks.find(a=>a.row===selected);
    svg(root,"line",{x1:active.x,y1:top,x2:active.x,y2:bottom,stroke:"#61777a","stroke-dasharray":"3 4"});
    function marker(mark) {
      const {row,x,y} = mark;
      if (row.status === "certified") {
        svg(root,"rect",{x:x-4,y:y-4,width:8,height:8,fill:colors.certified});
      } else {
        svg(root,"circle",{cx:x, cy:y, r:3.4,fill:"white",stroke:colors.numerical,"stroke-width":1.6});
      }
    }
    for (const mark of marks) if (mark!==active) marker(mark);
    marker(active);
    svg(root,"circle",{cx:active.x,cy:active.y,r:8,fill:"none",stroke:"#142c38","stroke-width":1.7});
  }

  function near(event) {
    const rect = $("chart").getBoundingClientRect();
    const u = event.clientX-rect.left, v = event.clientY-rect.top;
    const r = event.pointerType==="touch" ? 17 : 10;
    const distance = a => Math.hypot(u-a.x,v-a.y);
    return marks.filter(a=>distance(a)<=r).sort((a,b)=>distance(a)-distance(b));
  }
  $("chart").addEventListener("pointermove", event => {
    const hits = near(event);
    const tip = $("tooltip");
    tip.hidden = !hits.length;
    $("chart").style.cursor = hits.length ? "pointer" : "default";
    if (!hits.length) return;
    const {row,x,y} = hits[0];
    tip.textContent = row.id+"\nT⋆ "+preview(row.period,12)+
      (hits.length>1 ? "\n"+hits.length+" nearby records" : "");
    tip.style.left = Math.max(0,Math.min(x+10,$("chart").clientWidth-tip.offsetWidth))+"px";
    tip.style.top = (y<tip.offsetHeight+6 ? y+10 : y-tip.offsetHeight-6)+"px";
  });
  $("chart").addEventListener("pointerleave",()=>{$("tooltip").hidden=true;});
  $("chart").addEventListener("click",event=>{
    const hits = near(event);
    if (hits.length) choose(hits[(hits.findIndex(a=>a.row===selected)+1)%hits.length].row);
  });

  function render() { inspect(); table(); plot(); }
  function filter() {
    const term = $("pattern").value.trim().toLowerCase();
    const parent = $("parent").value, band = $("band").value;
    visible = points.filter(p=>
      (!term || p.id.toLowerCase().includes(term) || p.block.toLowerCase().includes(term)) &&
      (!parent || p.parent===Number(parent)) && (!band || Math.min(3,Math.floor(Number(p.period)/1000))===Number(band)));
    const sort = $("sort").value;
    visible.sort((a,b)=>{
      const dt = comparePeriods(a,b);
      if (sort==="parent" || sort==="m") return a[sort]-b[sort] || dt;
      return sort==="long" ? -dt : dt;
    });
    $("empty").hidden = visible.length>0;
    $("results").hidden = !visible.length;
    if (!visible.length) { marks=[]; selected=null; return; }
    choose(visible[0]);
  }

  $("pair-filter").addEventListener("click",()=>{
    $("parent").value = $("band").value = "";
    $("sort").value = "short";
    $("pattern").value = "S0028_41_30_";
    filter();
    $("pattern").focus({preventScroll:true});
    $("pattern").closest(".filters").scrollIntoView({block:"start"});
  });
  $("pattern").addEventListener("input",filter);
  for (const id of ["parent","band","sort"]) $(id).addEventListener("change",filter);
  $("reset").addEventListener("click",()=>{
    $("pattern").value = $("parent").value = $("band").value = "";
    $("sort").value = "short";
    filter();
  });
  $("prev-path").addEventListener("click",()=>choose(visible[visible.indexOf(selected)-1]));
  $("next-path").addEventListener("click",()=>choose(visible[visible.indexOf(selected)+1]));
  $("previous").addEventListener("click",()=>choose(visible[(page-1)*pageSize]));
  $("next").addEventListener("click",()=>choose(visible[(page+1)*pageSize]));
  toggle("groups","field",v=>{field=v;plot();});
  filter();
  if ("ResizeObserver" in window) new ResizeObserver(plot).observe($("plane"));
  else window.addEventListener("resize",plot);
})();
