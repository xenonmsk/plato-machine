"use strict";
const $=s=>document.querySelector(s), all=s=>[...document.querySelectorAll(s)],base=document.body.dataset.base,rev=document.body.dataset.release;
const lang=document.documentElement.lang,words=(en,ru,zh)=>lang==='ru'?ru:lang==='zh-hans'?zh:en;
const listen=(el,fn)=>el?.addEventListener("click",fn);
listen($(".menu"),()=>{$(".menu").setAttribute("aria-expanded",$("#nav").classList.toggle("shown"))});
listen($("#nav"),()=>{$("#nav").classList.remove("shown"); $(".menu").setAttribute("aria-expanded",false)});
let stage="all";
function filter(){
  let n=0,q=$("#find").value.toLowerCase();
  all(".entry").forEach(el=>{
    const s=el.dataset.status;
    el.hidden=!(stage==="all"||s===stage||stage==="past"&&!["active","on_hold"].includes(s))||!el.innerText.toLowerCase().includes(q)&&!el.textContent.toLowerCase().includes(q);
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
 let id=names.indexOf(names.includes(param)?param:el.dataset.default),seq=0,clock=.135,rate=1,track,values,pos,bounds,lay,visible=true,flat=atlas,go=!matchMedia("(prefers-reduced-motion: reduce)").matches;
 const colors=["#335d91","#222831","#66727d"];
 function playback(){
   $("#toggle").setAttribute("aria-label",go?words('Pause orbit','Пауза','暂停'):words('Play orbit','Запустить','播放'));
   $("#toggle .pause").style.display=go?"block":"none";
   $("#toggle .play").style.display=go?"none":"block";
 }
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
     ctx.strokeStyle="#ebedea";ctx.lineWidth=1;
     for(let j=0;j<Math.max(w,h);j+=30){ctx.beginPath();ctx.moveTo(j,0);ctx.lineTo(j,h);ctx.moveTo(0,j);ctx.lineTo(w,j);ctx.stroke()}
   }
   for(let j=0;j<3;j++){
     ctx.beginPath();ctx.setLineDash(flat?[[],[5,3],[2,3]][j]:[]);ctx.strokeStyle=colors[j];ctx.globalAlpha=flat?.66:.52;ctx.lineWidth=w>550?.94:.77;ctx.lineJoin="round";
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
   if(!flat){
     let a=clock*Math.PI*2;
     g.translate(w*.5,h*.5);
     g.rotate(.043*Math.sin(a));g.scale(1+.016*Math.cos(a*2),.968+.023*Math.cos(a));
     g.translate(-w*.5,-h*.5);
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
     let tail=Math.min(.049,5.8/track.period);
     for(let k=0;k<24;k++){
       const u=clock-tail*(1-k/24),v1=clock-tail*(1-(k+1)/24);
       g.globalAlpha=.12+.83*(k+1)/24;g.lineWidth=.75+k/26;
       if(u<0){arc(1+u,Math.min(1,1+v1));if(v1>0)arc(0,v1)}else arc(u,v1);
     }
   }
   g.globalAlpha=1;
   colors.forEach((color,j)=>{
     const x=P[2*j+1],y=P[2*j+2],r=flat?4.25:5.6;
     g.beginPath();g.fillStyle=color;g.arc(x,y,r,0,Math.PI*2);g.strokeStyle="white";g.lineWidth=2;g.stroke();g.fill();
     if(!flat){g.strokeStyle=color;g.globalAlpha=.2;g.beginPath();g.arc(x,y,r+3,0,Math.PI*2);g.lineWidth=.85;g.stroke();g.globalAlpha=1}
     const xx=x+(x>w-32?-14:13),yy=y+(y<24?16:-9);
     g.font='12px Ink, monospace';g.fillStyle=color;g.lineWidth=3.4;g.lineJoin='round';g.strokeStyle="white";g.strokeText(String(j+1),xx,yy);g.fillText(String(j+1),xx,yy);
   });
   g.restore();
   ctl.value=Math.round(clock*1e5);ctl.setAttribute("aria-valuetext",(clock*100).toFixed(1)+"%");
   if(atlas)$("#phase").textContent=(clock*track.period).toFixed(3);
 }
 let last=0;
 function tick(t){
  if(visible&&go&&track&&t-last>14){
    clock=(clock+rate*Math.min(t-last,80)/(atlas?32000:(track.period>200?48000:12000)))%1;last=t;draw();
  }
  requestAnimationFrame(tick)
 }
 async function load(k){
   id=(k+names.length)%names.length;
   const token=++seq,name=names[id];
   track=lay=null;g.clearRect(0,0,c.width,c.height);still.src=base+"orbits/"+name+".svg?v="+rev;still.hidden=false;
   $("#tag").textContent=name.toUpperCase();$("#fig").textContent=words("Fig. 0","Рис. 0","图 0")+(id+1);
   $("#inspect").href=atlas?base+"orbits/"+name+".json?v="+rev:(document.body.dataset.local||base)+"atlas/?v="+rev+"&orbit="+name;
   let r=await fetch(base+"orbits/"+name+".json?v="+rev);if(!r.ok)throw Error("Orbit data unavailable");
   let dto=await r.json();if(token!==seq)return;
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
   $("#attribution").textContent=name.includes("_")?words("Trisolaris · from Sofia ","Trisolaris · София ","Trisolaris · 索非亚 ")+Number(name.slice(1,5)):words("Sofia seed · Hristov et al.","София · Христов и соавт.","索非亚 · Hristov 等");
   $("#period-label").textContent="T = "+track.period.toFixed(5);
   if(atlas){
     $("#source").textContent=track.source;$("#period").textContent=track.period.toFixed(8);
     $("#download").href=base+"orbits/"+name+".json?v="+rev;
     all("[data-track]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.track===name));
     $("#desc").textContent=words(track.description, name.includes("_")?"Продолжение в атласе Trisolaris. Три тела равной массы.":"Три равные массы от остановки до остановки и обратно.",name.includes("_")?"Trisolaris 图集中的延拓解。三个等质量天体。":"三个等质量天体从静止出发，再次静止后沿原路返回。");$("#orbname").textContent=track.name;
     history.replaceState(null,"","?orbit="+name+"&v="+rev+location.hash);
   }
   clock=name==="s0002_15_8_-1"?.35644531:name==="s0919_9_1_1"?.35668945:.135;geom();still.hidden=true
 }
 new ResizeObserver(geom).observe(c);
 new IntersectionObserver(e=>{visible=e[0].isIntersecting}).observe(c);
 listen($("#toggle"),()=>{go=!go;playback()});
 listen($("#prev"),()=>load(id-1));listen($("#next"),()=>load(id+1));
 function seek(f){go=false;playback();clock=f;draw()}
 ctl.addEventListener("input",()=>seek(+ctl.value/1e5));
 all("[data-track]").forEach(b=>listen(b,()=>load(names.indexOf(b.dataset.track))));
 all("[data-time]").forEach(b=>listen(b,()=>seek(+b.dataset.time)));
 listen($("#plot"),()=>{flat=!flat;$("#plot").setAttribute("aria-pressed",flat);geom()});
 $("#speed")?.addEventListener("change",e=>{rate=+e.target.value});
 if(atlas)$("#plot").setAttribute("aria-pressed",true);playback();load(id);requestAnimationFrame(tick);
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
