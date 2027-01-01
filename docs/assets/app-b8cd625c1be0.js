"use strict";
const $=s=>document.querySelector(s), all=s=>[...document.querySelectorAll(s)],base=document.body.dataset.base;
const legacyURL=new URL(location.href);
// Preserve pre-R45 links to the home surface explanation, in the same locale.
if (legacyURL.hash === '#map' && /\/about\/(?:index\.html)?$/.test(legacyURL.pathname)) {
  const mapLink = document.querySelector('#map a');
  if (mapLink) location.replace(mapLink.href);
}
const releaseParams=["v","rev","version"];
if(releaseParams.some(key=>legacyURL.searchParams.has(key))){
  releaseParams.forEach(key=>legacyURL.searchParams.delete(key));
  history.replaceState(null,"",legacyURL.pathname+legacyURL.search+legacyURL.hash);
}
// Open an article from a bookmark even if it is in a collapsed reading list.
function revealPaper(){
  const id=location.hash.slice(1);
  if(!id.startsWith("p-")) return;
  const article=document.getElementById(id);
  const reading=article?.closest("details.reading");
  if(reading && !reading.open){
    reading.open=true;
    article.scrollIntoView({block:"start"});
  }
}
window.addEventListener("hashchange",revealPaper);
revealPaper();
const orbitFiles={"orbits/s0002.json":"orbits/s0002-911ae148021e.json","orbits/s0002.svg":"orbits/s0002-d5e85dfe52c9.svg","orbits/s0002_15_8_-1.json":"orbits/s0002_15_8_-1-7423264cd661.json","orbits/s0002_15_8_-1.svg":"orbits/s0002_15_8_-1-52e6c196ad35.svg","orbits/s0028_10_7_1.json":"orbits/s0028_10_7_1-dbfa1a34a676.json","orbits/s0028_10_7_1.svg":"orbits/s0028_10_7_1-5879eda91b32.svg","orbits/s0068.json":"orbits/s0068-5708b636ace0.json","orbits/s0068.svg":"orbits/s0068-3622cf55b47f.svg","orbits/s0068_7_3_1.json":"orbits/s0068_7_3_1-be5e50317c89.json","orbits/s0068_7_3_1.svg":"orbits/s0068_7_3_1-8d4193a9d395.svg","orbits/s0919.json":"orbits/s0919-0fec5cad1fd9.json","orbits/s0919.svg":"orbits/s0919-dce341667515.svg","orbits/s0919_9_1_1.json":"orbits/s0919_9_1_1-97e344007268.json","orbits/s0919_9_1_1.svg":"orbits/s0919_9_1_1-0ee6a02f66a0.svg","orbits/s1367.json":"orbits/s1367-1a09c5209e2e.json","orbits/s1367.svg":"orbits/s1367-18e6f4e52259.svg","orbits/s1367_5_2_1.json":"orbits/s1367_5_2_1-34bc0decff38.json","orbits/s1367_5_2_1.svg":"orbits/s1367_5_2_1-42cef8461197.svg"};
const resource=(name,ext)=>base+orbitFiles["orbits/"+name+"."+ext];
const lang=document.documentElement.lang,words=(en,ru,zh)=>lang==='ru'?ru:lang==='zh-hans'?zh:en;
const listen=(el,fn)=>el?.addEventListener("click",fn);
listen($(".menu"),()=>{$(".menu").setAttribute("aria-expanded",$("#nav").classList.toggle("shown"))});
listen($("#nav"),()=>{$("#nav").classList.remove("shown"); $(".menu").setAttribute("aria-expanded",false)});
let stage="all";
function filter(){
  let n=0,q=$("#find").value.toLowerCase();
  all(".entry").forEach(el=>{
    const s=el.dataset.status;
    el.hidden=!(stage==="all"||s===stage||stage==="past"&&!["active","on_hold","audit"].includes(s))||!el.innerText.toLowerCase().includes(q)&&!el.textContent.toLowerCase().includes(q);
    if(!el.hidden)n++;
  });
  $("#research sup").textContent=n;
  $("#empty").hidden=!!n;
}
all("[data-filter]").forEach(b=>listen(b,()=>{stage=b.dataset.filter;all("[data-filter]").forEach(btn=>btn.setAttribute("aria-pressed",btn===b));filter()}));
listen($("#search"),()=>{let f=$(".filter"); f.hidden=!f.hidden;$("#search").setAttribute("aria-expanded",!f.hidden);if(f.hidden){$("#find").value="";filter()}else $("#find").focus()});
$("#find")?.addEventListener("input",filter);
if($(".scene"))showOrbit();
function showOrbit(){
 const el=$(".scene"),c=el.querySelector("canvas"),g=c.getContext("2d"),still=el.querySelector("img"),names=el.dataset.orbits.split(","),ctl=$(".scrub"),atlas=!!$("#plot");
 const param=new URLSearchParams(location.search).get("orbit");
 const motion=matchMedia('(prefers-reduced-motion: reduce)');
 let id=names.indexOf(names.includes(param)?param:el.dataset.default),seq=0,clock=.135,rate=1,track,values,pos,bounds,lay,visible=true,flat=atlas,go=!motion.matches;
 const colors=["#365e87","#303840","#667581"];
 function playback(){
   $("#toggle").setAttribute("aria-label",go?words('Pause orbit','Пауза','暂停'):words('Play orbit','Запустить','播放'));
   $("#toggle .pause").style.display=go?"block":"none";
   $("#toggle .play").style.display=go?"none":"block";
 }
 let density=0;
 function geom(){
   if(!track)return;
   const w=c.clientWidth,h=c.clientHeight,r=Math.min(2,window.devicePixelRatio||1);
   if(!w||!h)return;
   c.width=Math.round(w*r);c.height=Math.round(h*r);
   let k=Math.min((w-50)/(bounds[2]-bounds[0]),(h-48)/(bounds[3]-bounds[1]));
   pos=values.map(a=>a.map((x,j)=>j===0?x:j%2?w/2+(x-(bounds[0]+bounds[2])/2)*k:h/2-(x-(bounds[1]+bounds[3])/2)*k));
   lay=document.createElement("canvas");lay.width=c.width;lay.height=c.height;
   const ctx=lay.getContext("2d");ctx.scale(r,r);
   if(flat){
     ctx.strokeStyle="#f0f1f1";ctx.lineWidth=1;
     for(let j=0;j<Math.max(w,h);j+=30){ctx.beginPath();ctx.moveTo(j,0);ctx.lineTo(j,h);ctx.moveTo(0,j);ctx.lineTo(w,j);ctx.stroke()}
   }
   // Total outbound length in units of the orbital bounding diagonal.
   // This affects only drawing density, never the projection or flight clock.
   let length=0;
   for(let i=1;i<pos.length&&pos[i][0]<=.500001;i++){
     for(let v=1;v<=5;v+=2)length+=Math.hypot(pos[i][v]-pos[i-1][v],pos[i][v+1]-pos[i-1][v+1]);
   }
   density=length/Math.max(1,k*Math.hypot(bounds[2]-bounds[0],bounds[3]-bounds[1]));
   const weight=Math.min(1,Math.sqrt(10/Math.max(1,density)));
   for(let j=0;j<3;j++){
     ctx.beginPath();ctx.setLineDash(flat?[[],[5,3],[2,3]][j]:[]);ctx.strokeStyle=colors[j];ctx.globalAlpha=flat?.21*weight:.145*weight;ctx.lineWidth=w>550?.61:.54;ctx.lineJoin="round";
     for(let i=0;i<pos.length&&pos[i][0]<=.500001;i++)ctx.lineTo(pos[i][2*j+1],pos[i][2*j+2]);
     ctx.stroke();
   }
   g.setTransform(r,0,0,r,0,0);

   draw()
 }
 function point(t){
   t=(t+1)%1;let lo=0,hi=pos.length-1;
   while(lo+1<hi){let m=(lo+hi)>>1;if(pos[m][0]<=t)lo=m;else hi=m}
   let a=pos[lo],b=pos[hi],u=(t-a[0])/(b[0]-a[0]);return a.map((x,j)=>x+u*(b[j]-x));
 }
 function strokeAt(t,v) {
   // The endpoints and every interior vertex are on the same sampled path.
   let hi=pos.length-1,lo=0;
   while(lo+1<hi){let j=(lo+hi)>>1;if(pos[j][0]<=t)lo=j;else hi=j}
   const l=pos[lo],r=pos[hi],u=(t-l[0])/(r[0]-l[0]);
   g.lineTo(l[v]+(r[v]-l[v])*u,l[v+1]+(r[v+1]-l[v+1])*u);
   return lo+1;
 }
 function draw(){
   if(!lay)return;
   const w=c.clientWidth,h=c.clientHeight;
   g.clearRect(0,0,w,h);g.save();
   // Only the optional rotating view changes orientation. Keep both axes at one scale.
   if(atlas&&!flat){
     g.translate(w*.5,h*.5);g.rotate(.026*Math.sin(2*Math.PI*clock));g.translate(-w*.5,-h*.5);
   }
   g.drawImage(lay,0,0,w,h);g.lineCap="round";
   const P=point(clock);
   for(let j=0;j<3;j++){
     const v=j*2+1;
     g.strokeStyle=colors[j];g.lineJoin="round";
     // Work along the true timeline, including extra close-approach nodes.
     const arc=(a,b)=>{
       g.beginPath();
       for(let i=strokeAt(a,v);i<pos.length&&pos[i][0]<b;i++)g.lineTo(pos[i][v],pos[i][v+1]);
       strokeAt(b,v);g.stroke()
     };
     let tail=Math.min(.031,3.2/track.period,.54/Math.max(density,1));
     for(let k=0;k<40;k++){
       const u=clock-tail*(1-k/40),v1=clock-tail*(1-(k+1)/40);
       const u2=(k+1)/40;g.globalAlpha=.78*u2*u2*(3-2*u2);g.lineWidth=.32+u2*.81;
       if(u<0){arc(1+u,Math.min(1,1+v1));if(v1>0)arc(0,v1)}else arc(u,v1);
     }
   }
   g.globalAlpha=1;
   const used=[];
   colors.forEach((color,j)=>{
     const x=P[2*j+1],y=P[2*j+2],r=flat?3.5:4.25;
     g.beginPath();g.fillStyle=color;g.arc(x,y,r,0,Math.PI*2);g.strokeStyle="white";g.lineWidth=2;g.stroke();g.fill();
     if(!flat){g.strokeStyle=color;g.globalAlpha=.2;g.beginPath();g.arc(x,y,r+3,0,Math.PI*2);g.lineWidth=.85;g.stroke();g.globalAlpha=1}
     // Preserve each physical centre even when the annotations have to fan out.
     const options=[[10,-10],[-16,-10],[10,16],[-16,16],[-4,-17],[-4,22],[18,4],[-24,4]];
     const ok=([a,b])=>a>=4&&a<=w-12&&b>=13&&b<=h-4&&
       used.every(([u,v])=>Math.abs(a-u)>12||Math.abs(b-v)>14)&&
       [1,3,5].every(t=>Math.abs(P[t]-a-3.6)>10||Math.abs(P[t+1]-b+4)>11);
     const [xx,yy]=options.map(([dx,dy])=>[x+dx,y+dy]).find(ok)||[x-4,y-17];
     used.push([xx,yy]);
     g.font='12px Ink, monospace';g.fillStyle=color;g.lineWidth=3.4;g.lineJoin='round';g.strokeStyle="white";g.strokeText(String(j+1),xx,yy);g.fillText(String(j+1),xx,yy);
   });
   g.restore();
   ctl.value=Math.round(clock*1e5);ctl.setAttribute("aria-valuetext",(clock*100).toFixed(1)+"%");
   if(atlas)$("#phase").textContent=(clock*track.period).toFixed(3);
 }
 let last=0,tokenFrame=0;
 function requestTick(){
   cancelAnimationFrame(tokenFrame);
   last=0;
   if(visible&&go&&track&&!document.hidden)tokenFrame=requestAnimationFrame(tick);
 }
 function tick(t){
   if(!visible||!go||!track||document.hidden)return;
   if(!last)last=t;
   if(t-last>=1000/40){
     clock=(clock+rate*(t-last)/(atlas?64000:(track.period>200?96000:48000)))%1;
     last=t;draw();
   }
   tokenFrame=requestAnimationFrame(tick);
 }
 document.addEventListener('visibilitychange',requestTick);
 motion.addEventListener('change',()=>{if(motion.matches){go=false;playback();requestTick()}});
 async function load(k){
   id=(k+names.length)%names.length;
   const token=++seq,name=names[id];
   track=lay=null;g.clearRect(0,0,c.width,c.height);still.src=resource(name,"svg");still.hidden=false;
   $("#tag").textContent=name.toUpperCase();$("#fig").textContent=words("Fig. 0","Рис. 0","图 0")+(id+1);
   $("#inspect").href=atlas?resource(name,"json"):(document.body.dataset.local||base)+"atlas/?orbit="+name;
   // Never leave the previous orbit's period or download next to the new image.
   $("#period-label").textContent="T = —";
   $("#attribution").textContent="";
   ctl.disabled=true;
   if(atlas){
     $("#orbname").textContent=name.toUpperCase();
     for(const selector of ["#period","#phase","#source"]) $(selector).textContent="—";
     $("#desc").textContent="";
     $("#download").hidden=true;
     $("#download").removeAttribute("href");
     all("[data-track]").forEach(b=>b.setAttribute("aria-pressed","false"));
   }
   let dto;
   try{
     const r=await fetch(resource(name,"json"));
     if(!r.ok)throw Error("Orbit data unavailable");
     dto=await r.json();
   }catch{
     if(token===seq){
       $("#tag").textContent=words("Retry","Повторить","重试");
       $("#inspect").href=location.pathname+"?orbit="+name;
       if(atlas)$("#desc").textContent=words("Playback unavailable. Retry this orbit.","Анимация недоступна. Выберите орбиту повторно.","暂时无法播放，请重新选择轨道。");
     }
     return;
   }
   if(token!==seq)return;
   ctl.disabled=false;
   track=dto;let n=dto.points.length-1;
   values=dto.points.map((p,i)=>[i,...p]).concat(dto.detail||[]).sort((a,b)=>a[0]-b[0]);
   bounds=[Infinity,Infinity,-Infinity,-Infinity];
   for(let p of values){
     p[0]/=n;
     for(let j=1;j<=5;j+=2){
       bounds[0]=Math.min(bounds[0],p[j]);bounds[1]=Math.min(bounds[1],p[j+1]);
       bounds[2]=Math.max(bounds[2],p[j]);bounds[3]=Math.max(bounds[3],p[j+1]);
     }
   }
   $("#attribution").textContent=name.includes("_")?words("Trisolaris · Sofia catalogue, row ","Trisolaris · Софийский каталог, строка ","Trisolaris · 索非亚目录第 ")+Number(name.slice(1,5))+(lang==="zh-hans"?" 行":""):words("Sofia seed · Hristov et al.","Исходные данные из софийского каталога Христова и соавторов","索非亚目录中的参考轨道 · Hristov 等");
   $("#period-label").textContent="T = "+track.period.toFixed(5);
   if(atlas){
     $("#source").textContent=name.includes("_")?words(track.source,"Атлас Trisolaris · ","Trisolaris 图集 · ")+(lang==="en"?"":track.name):words(track.source,"Софийский каталог · "+track.name,"索非亚目录 · "+track.name);$("#period").textContent=track.period.toFixed(8);
     $("#download").href=resource(name,"json");$("#download").hidden=false;
     all("[data-track]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.track===name));
     $("#desc").textContent=words(name.includes("_")?"Found by Trisolaris using Sofia row "+Number(name.slice(1,5))+" as a starting point. Three equal masses.":track.description, name.includes("_")?"Орбита трёх равных масс, найденная в Trisolaris по данным софийского каталога.":"Три равные массы от остановки до остановки и обратно.",name.includes("_")?"Trisolaris 从索非亚目录条目出发找到的等质量三体轨道。":"三个等质量天体从静止出发，再次静止后沿原路返回。");$("#orbname").textContent=track.name;
     const chosen=new URL(location.href);
     if (chosen.searchParams.has("orbit")||name!==el.dataset.default) chosen.searchParams.set("orbit",name);
     history.replaceState(null,"",chosen.pathname+chosen.search+chosen.hash);
   }
   clock=name==="s0002_15_8_-1"?.35644531:name==="s0919_9_1_1"?.35668945:.135;geom();still.hidden=true;requestTick()
 }
 new ResizeObserver(geom).observe(c);
 new IntersectionObserver(e=>{visible=e[0].isIntersecting;requestTick()}).observe(c);
 listen($("#toggle"),()=>{go=!go;playback();requestTick()});
 listen($("#prev"),()=>load(id-1));listen($("#next"),()=>load(id+1));
 function seek(f){go=false;playback();requestTick();clock=f;draw()}
 ctl.addEventListener("input",()=>seek(+ctl.value/1e5));
 all("[data-track]").forEach(b=>listen(b,()=>load(names.indexOf(b.dataset.track))));
 all("[data-time]").forEach(b=>listen(b,()=>seek(+b.dataset.time)));
 listen($("#plot"),()=>{flat=!flat;$("#plot").setAttribute("aria-pressed",flat);geom()});
 $("#speed")?.addEventListener("change",e=>{rate=+e.target.value});
 if(atlas)$("#plot").setAttribute("aria-pressed",true);playback();load(id);
}
if($("#catalog")){
  let rows=all("[data-orbit]"),idx=0;
  const pageSize=10;
  function catalog(jump){
    const q=$("#orbitquery").value.toLowerCase().trim(),k=$("#order").value,range=+$("#range").value;
    let found=rows.filter(el=> {
      let t=+el.dataset.period;
      return (el.id.toLowerCase().includes(q)||el.dataset.parent===q)&&(!range||range===(t<1000?1:t<2000?2:3));
    });
    found.sort((a,b)=>(k==="length"?-1:1)*(+a.dataset[k]- +b.dataset[k])||a.id.localeCompare(b.id));
    let pageCount=Math.ceil(found.length/pageSize);
    if(jump)idx=Math.max(0,Math.floor(found.indexOf(jump)/pageSize));
    const offset=idx*pageSize;
    rows.forEach(el=>{el.hidden=true;el.open=false});
    found.slice(offset,offset+pageSize).forEach(el=>{el.hidden=false;$("#catalog").append(el)});
    $("#matches").textContent=found.length+' / '+rows.length;
    $("#pagecount").textContent=(pageCount?idx+1:0)+' / '+pageCount;
    $("#earlier").disabled=idx===0;$("#later").disabled=idx+1>=pageCount;
    if(jump){jump.open=true;jump.scrollIntoView({block:"center"})}
  }
  ["#order","#orbitquery","#range"].forEach(sel=>$(sel).addEventListener("input",()=>{idx=0;catalog()}));
  for(let dir of [-1,1])listen($(dir<0?"#earlier":"#later"),()=>{idx+=dir;catalog();$(".cathead").scrollIntoView({block:"start"})});
  function byHash(){
    let el=rows.find(item=>item.id===location.hash.slice(1));
    if(el){$("#orbitquery").value="";$("#range").value="0"}
    catalog(el);
  }
  byHash();window.addEventListener("hashchange",byHash);
}
if(location.hostname==="platomachine.ru")fetch("/check",{cache:"no-store",credentials:"omit"}).catch(()=>{});
const locale=$('.locale'),nav=$('#nav'),menu=$('.menu');
if(locale){
 const closeMenu=()=>{nav.classList.remove('shown');menu.setAttribute('aria-expanded','false')};
 listen(menu,()=>{locale.open=false});
 locale.addEventListener('toggle',()=>{if(locale.open)closeMenu()});
 document.addEventListener('click',e=>{if(!locale.contains(e.target))locale.open=false;if(!nav.contains(e.target)&&!menu.contains(e.target))closeMenu()});
 document.addEventListener('keydown',e=>{if(e.key==='Escape'){if(locale.open)locale.querySelector('summary').focus();if(nav.classList.contains('shown'))menu.focus();closeMenu();locale.open=false}});
 listen(locale,()=>{for(const a of locale.querySelectorAll('a')){
   const url=new URL(a.href);
   const orbit=new URL(location.href).searchParams.get('orbit');
   if(orbit&&/^[sS][0-9_-]+$/.test(orbit))url.searchParams.set('orbit',orbit);
   url.hash=location.hash;a.href=url;
 }});
}
all(".motif").forEach(fig=>{
 let live=false;
 const b=fig.querySelector('button');
 const state=()=>{const halted=b.getAttribute("aria-pressed")==="true";b.setAttribute('aria-label',halted?words('Play','Запустить','播放'):words('Pause','Пауза','暂停'));b.textContent=halted?'▷':'Ⅱ';fig.classList.toggle("is-static",halted||!live||document.hidden)};
 listen(b,()=>{b.setAttribute("aria-pressed",String(b.getAttribute("aria-pressed")!=="true"));state()});
 new IntersectionObserver(e=>{live=e[0].isIntersecting;state()}).observe(fig);
 document.addEventListener('visibilitychange',state);state();
});

// Opening an explanation holds the illustrated instant until the reader resumes.
all("details.explain").forEach(note=>note.addEventListener("toggle",()=>{
  if (!note.open) return;
  const panel=note.closest("figure");
  const button=panel?.querySelector(".animate, #toggle, [data-es=play]");
  if(!button) return;
  if(button.matches(".animate") && button.getAttribute("aria-pressed")!=="true" ||
     button.id==="toggle" && button.querySelector(".pause")?.style.display!=="none" ||
     button.matches("[data-es=play]") && panel.querySelector("[data-es=pause-icon]")?.style.display!=="none") button.click();
}));

// A plotted coordinate can stand for multiple catalogue rows. Keep every
// physical coordinate unchanged and offer links for overlapping markers.
const scatter=$(".scatter svg");
if(scatter&&typeof HTMLDialogElement!=="undefined"&&HTMLDialogElement.prototype.showModal){
 const points=Array.from(scatter.querySelectorAll("a circle"),c=>({
   link:c.parentNode,x:+c.getAttribute("cx"),y:+c.getAttribute("cy"),r:+c.getAttribute("r"),
   label:c.querySelector("title").textContent
 }));
 const picker=document.createElement("dialog");
 picker.className="record-picker";
 picker.setAttribute("aria-labelledby","picker-title");
 const title=document.createElement("h3"),close=document.createElement("button"),list=document.createElement("div");
 title.id="picker-title";
 title.textContent=words("Choose a record","Выберите запись","选择记录");
 close.textContent=words("Close","Закрыть","关闭");
 picker.append(title,close,list);
 scatter.after(picker);
 listen(close,()=>picker.close());
 listen(picker,e=>{if(e.target===picker){
   const b=picker.getBoundingClientRect();
   if(e.clientX<b.left||e.clientX>b.right||e.clientY<b.top||e.clientY>b.bottom)picker.close();
 }});
 for(const p of points){
   const nearby=points.filter(q=>Math.hypot(p.x-q.x,p.y-q.y)<=p.r+q.r)
     .sort((a,b)=>a.x-b.x||a.label.localeCompare(b.label));
   if(nearby.length<2)continue;
   p.link.setAttribute("aria-haspopup","dialog");
   listen(p.link,e=>{
     if(e.altKey||e.ctrlKey||e.metaKey||e.shiftKey||e.defaultPrevented)return;
     e.preventDefault();
     list.replaceChildren(...nearby.map(q=>{
       const a=document.createElement("a");
       a.href=q.link.getAttribute("href");
       a.textContent=q.label.replace(" · "," · T* = ");
       return a;
     }));
     picker.showModal();
   });
 }
}

// One native slider per chart. The static day titles also work without scripts.
const charts=all(".spark");
if(charts.length){
  const tip=document.createElement("div");
  tip.className="day-tip";
  tip.setAttribute("aria-hidden","true");
  tip.hidden=true;
  document.body.append(tip);
  let selected;
  function dismiss(){
    tip.hidden=true;
    selected?.classList.remove("selected");
    selected=null;
  }
  document.addEventListener("pointerdown",dismiss,true);
  document.addEventListener("keydown",e=>{if(e.key==="Escape")dismiss()});
  window.addEventListener("resize",dismiss);
  window.addEventListener("scroll",dismiss,{passive:true});
  charts.forEach(chart=>{
    const days=[...chart.querySelectorAll("i")], control=document.createElement("input");
    const name=chart.closest(".entry")?.querySelector(".micro")?.textContent;
    control.type="range";
    control.min=1;
    control.max=control.value=days.length;
    control.style.setProperty("--day",100/days.length+"%");
    control.setAttribute("aria-label",(name?name+" · ":"")+chart.getAttribute("aria-label"));
    control.setAttribute("aria-valuetext",days.at(-1).title);
    chart.removeAttribute("role");
    chart.removeAttribute("aria-label");
    chart.querySelector(".bars").setAttribute("aria-hidden","true");
    chart.append(control);
    function show(){
      dismiss();
      selected=days[control.value-1];
      selected.classList.add("selected");
      control.setAttribute("aria-valuetext",selected.title);
      tip.textContent=selected.title.replace(" · ","\n");
      tip.hidden=false;
      const r=selected.getBoundingClientRect(), w=tip.offsetWidth, h=tip.offsetHeight;
      tip.style.left=Math.max(12,Math.min(document.documentElement.clientWidth-w-12,r.left+(r.width-w)/2))+"px";
      const below=r.bottom+h+20<innerHeight&&(innerWidth<=640||r.top<h+20);
      tip.style.top=(below?r.bottom+16:Math.max(4,r.top-h-16))+"px";
    }
    control.addEventListener("pointermove",e=>{
      if(e.pointerType!=="mouse"||e.buttons)return;
      const r=control.getBoundingClientRect();
      control.value=1+Math.floor(days.length*(e.clientX-r.left)/r.width);
      show();
    });
    control.addEventListener("pointerleave",e=>{if(e.pointerType==="mouse")dismiss()});
    ["input","focus","click"].forEach(event=>control.addEventListener(event,show));
    control.addEventListener("blur",dismiss);
  });
}
