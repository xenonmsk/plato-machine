// Spatial samples of a release-to-brake flight. Each subpath starts from
// its own shooting node. Point spacing is not a clock.
(() => {
  "use strict";
  const $ = id => document.getElementById(id);
  const canvas = $("tracks");
  const palette = ["#156395", "#b84c13", "#007565"];
  const slider = $("segment");
  let current, focus = 0;

  function decode(row) {
    const pack = window.orbitPaths;
    if (!pack || pack.format !== 1 || !Object.hasOwn(pack.orbits, row.id)) return;
    const item = pack.orbits[row.id];
    const [xmin,ymin,xmax,ymax] = item.bounds;
    const span = Math.max(xmax - xmin,ymax - ymin);
    if (!(xmax > xmin && ymax > ymin && Number.isFinite(span))) return;
    const text = atob(item.data);
    const data = Uint8Array.from(text, ch => ch.charCodeAt(0));
    const input = new DataView(data.buffer);
    let cursor = 0, size = 0;
    function read() {
      const value = input.getUint16(cursor,true);
      cursor += 2;
      return value;
    }
    const bodies = [];
    for (let i=0;i<3;i++) {
      const legs = [];
      for (let leg=0;leg<2*row.m;leg++) {
        const n = read();
        if (n<2 || cursor+4*n > data.length) return;
        const line = new Float64Array(2*n);
        for (let j=0;j<n;j++) {
          line[2*j] = xmin + read()*span/65535;
          line[2*j+1] = ymin + read()*span/65535;
        }
        legs.push(line);
        size += n;
      }
      bodies.push(legs);
    }
    if (cursor!==data.length || size!==item.vertices) return;
    // Reject stale releases if a numerical record was replaced.
    const start = [[-.5,0],[.5,0],[Number(row.x),Number(row.y)]];
    for (let k=0;k<3;k++) {
      const [x,y] = bodies[k][0];
      if (Math.hypot(x-start[k][0],y-start[k][1]) > 1e-6+span*.000011) return;
    }
    return {row, item, bodies};
  }

  function displayChecks() {
    const {row,item} = current;
    $("trajectory-id").textContent = row.id;
    const sci = n => n.toExponential(2).replace("e-","e−");
    const fields = [
      ["Shooting labels",item.order.join(", ")],
      ["Integrated legs",2*row.m],
      ["Sampled states",item.samples.toLocaleString("en-US")],
      ["Position gap at release",sci(item.start_gap)],
      ["Position gap at next brake",sci(item.end_gap)],
      ["Largest brake speed",sci(item.brake_speed)],
      ["Largest joint gap in position",sci(item.joint_position)],
      ["Largest joint gap in velocity",sci(item.joint_velocity)]
    ];
    const detail = $("path-checks");
    detail.replaceChildren();
    for (const [label,value] of fields) {
      const term = document.createElement("dt"), datum = document.createElement("dd");
      term.textContent = label;
      datum.textContent = value;
      detail.append(term,datum);
    }
  }

  function draw() {
    if (!current || $("trajectory").hidden) return;
    const width = canvas.clientWidth, height = canvas.clientHeight;
    if (!width || !height) return;
    const ratio = Math.min(window.devicePixelRatio || 1,3);
    canvas.width = Math.round(width*ratio);
    canvas.height = Math.round(height*ratio);
    const ctx = canvas.getContext("2d");
    ctx.scale(canvas.width/width,canvas.height/height);
    const {row,item,bodies} = current;
    const [xmin,ymin,xmax,ymax] = item.bounds;
    const k = Math.min((width-36)/(xmax-xmin),(height-60)/(ymax-ymin));
    const x = q => width/2 + k*(q-(xmin+xmax)/2);
    const y = q => (height-24)/2 - k*(q-(ymin+ymax)/2);
    const node = Number(slider.value);
    const label = node ? node+" of "+row.m : "All "+row.m;
    $("range-text").value = label;
    slider.setAttribute("aria-valuetext",label);
    canvas.setAttribute("aria-label","Numerical paths of "+row.id+" in the release frame. "+
      (focus ? "Body "+focus+" highlighted. " : "All three bodies. ")+
      (node ? "Two flights around node "+node+"." : "Half-period from release to next stop."));
    const from = node ? 2*node-2 : 0;
    const to = node ? 2*node : 2*row.m;
    ctx.lineCap = "round";
    ctx.lineJoin = "round";
    ctx.globalCompositeOperation = "multiply";
    function stroke(legs, i, first, last, faint) {
      ctx.beginPath();
      for (let j=first;j<last;j++) {
        const line = legs[j];
        ctx.moveTo(x(line[0]), y(line[1]));
        for (let p=2;p<line.length;p+=2) ctx.lineTo(x(line[p]),y(line[p+1]));
      }
      ctx.strokeStyle = palette[i];
      ctx.lineWidth = faint ? .8 : node ? 1.7 : item.vertices > 20000 ? .93 : 1.16;
      ctx.globalAlpha = faint ? .105 : focus || node ? .95 : .81;
      ctx.stroke();
    }
    const show = i => !focus || focus===i+1;
    if (node || focus) {
      bodies.forEach((body,i)=>{
        if (node || !show(i)) stroke(body,i,0,body.length,true);
      });
    }
    bodies.forEach((body,i)=>{
      if (show(i)) stroke(body,i,from,to,false);
    });
    ctx.globalAlpha = 1;
    ctx.globalCompositeOperation = "source-over";
    for (const end of [false,true]) {
      bodies.forEach((body,i)=>{
        if (!show(i)) return;
        const leg = body[end ? to-1 : from];
        const p = end ? leg.length-2 : 0;
        // At some brakes two endpoint marks are closer than a pixel.
        // Leave the central launch mark visible inside the final ring.
        const overlap = end && bodies.some((body,b)=>{
          const start = body[from];
          return show(b) && Math.hypot(leg[p]-start[0],leg[p+1]-start[1])*k<8;
        });
        ctx.beginPath();
        ctx.arc(x(leg[p]),y(leg[p+1]),overlap ? 7.2 : 4.6,0,2*Math.PI);
        ctx.fillStyle = end ? "white" : palette[i];
        if (!overlap) ctx.fill();
        ctx.lineWidth = end ? 2 : 1.3;
        ctx.strokeStyle = end ? palette[i] : "white";
        ctx.stroke();
      });
    }
    // A physical horizontal length at the same scale as both canvas axes.
    const ideal = Math.min(114,.25*width)/k;
    const decade = 10**Math.floor(Math.log10(ideal));
    const length = [5,2,1].find(q=>q*decade<=ideal)*decade;
    const right = 8 + length*k, bottom = height-11;
    ctx.lineWidth = 1.25;
    ctx.strokeStyle = ctx.fillStyle = "#314f59";
    ctx.beginPath();
    ctx.moveTo(8,bottom-3); ctx.lineTo(8,bottom+3);
    ctx.moveTo(8,bottom); ctx.lineTo(right,bottom);
    ctx.moveTo(right,bottom-3); ctx.lineTo(right,bottom+3);
    ctx.stroke();
    ctx.font = "12px -apple-system, sans-serif";
    ctx.fillText(Number(length.toPrecision(4))+" × base",right+8,bottom+4);
  }

  window.showOrbitPath = row => {
    try {
      current = decode(row);
    } catch {
      current = null;
    }
    $("trajectory").hidden = !current;
    $("no-path").hidden = Boolean(current);
    if (!current) return;
    slider.max = row.m;
    slider.value = 0;
    displayChecks();
    draw();
  };

  slider.addEventListener("input",draw);
  const controls = $("track").querySelectorAll("button");
  controls.forEach(button=>button.addEventListener("click",()=>{
    focus=Number(button.dataset.body);
    controls.forEach(b=>b.setAttribute("aria-pressed",String(b===button)));
    draw();
  }));
  if ("ResizeObserver" in window) new ResizeObserver(draw).observe(canvas);
  else window.addEventListener("resize",draw);
})();
