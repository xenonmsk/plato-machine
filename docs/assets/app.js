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
 const colors=["#4274da","#f37961","#26aa8d"];
 const film=document.createElement("canvas");film.setAttribute("aria-hidden","true");c.after(film);
 let render;
 try{render=window.createOrbitCinema(film)}catch{film.remove()}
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
   let k=Math.min((w-25)/(bounds[2]-bounds[0]),(h-20)/(bounds[3]-bounds[1]));
   pos=values.map(a=>a.map((x,j)=>j===0?x:j%2?w/2+(x-(bounds[0]+bounds[2])/2)*k:h/2-(x-(bounds[1]+bounds[3])/2)*k));
   lay=document.createElement("canvas");lay.width=c.width;lay.height=c.height;
   const ctx=lay.getContext("2d");ctx.scale(r,r);
   if(flat){
     ctx.strokeStyle="#ebedea";ctx.lineWidth=1;
     for(let j=0;j<Math.max(w,h);j+=30){ctx.beginPath();ctx.moveTo(j,0);ctx.lineTo(j,h);ctx.moveTo(0,j);ctx.lineTo(w,j);ctx.stroke()}
   }
   for(let j=0;j<3;j++){
     ctx.beginPath();ctx.strokeStyle=colors[j];ctx.globalAlpha=flat?.68:.71;ctx.lineWidth=w>550?1.45:1.18;ctx.lineJoin="round";
     for(let i=0;i<pos.length&&pos[i][0]<=.500001;i++)ctx.lineTo(pos[i][2*j+1],pos[i][2*j+2]);
     ctx.stroke();
   }
   g.setTransform(r,0,0,r,0,0);
   if(render){try{render.setTrack(track,values,bounds)}catch{render=null;film.remove()}}
   draw()
 }
 function point(t){
   t=(t+1)%1;let lo=0,hi=pos.length-1;
   while(lo+1<hi){let m=(lo+hi)>>1;if(pos[m][0]<=t)lo=m;else hi=m}
   let a=pos[lo],b=pos[hi],u=(t-a[0])/(b[0]-a[0]);return a.map((x,j)=>x+u*(b[j]-x));
 }
 function draw(){
   if(!lay)return;
   let w=c.clientWidth,h=c.clientHeight;
   c.style.opacity=render&&!flat?'0':'1';film.style.visibility=render&&!flat?'visible':'hidden';
   if(render&&!flat){render.draw(clock)}
   else{
   g.clearRect(0,0,w,h);g.drawImage(lay,0,0,w,h);g.lineCap='round';
   if(!flat){
     let a=point(clock-.052);
     for(let i=1;i<=115;i++){
       let b=point(clock-.052*(1-i/115));
       g.globalAlpha=.02+.88*(i/115)**1.8;g.lineWidth=1+(i/115)*1.9;
       for(let j=1;j<=5;j+=2){
         g.beginPath();g.strokeStyle=colors[j>>1];g.moveTo(a[j],a[j+1]);g.lineTo(b[j],b[j+1]);g.stroke()
       }a=b
     }
   }
   let p=point(clock);g.globalAlpha=1;
   colors.forEach((color,j)=>{
     let x=p[2*j+1],y=p[2*j+2],r=flat?4:Math.min(8.3,Math.max(5.6,w*.013));
     let light=g.createRadialGradient(x-r*.34,y-r*.44,0,x,y,r*1.08);
     light.addColorStop(0,"#ffffff");light.addColorStop(.27,color);light.addColorStop(.72,color);light.addColorStop(1,["#274277","#b9472e","#116b5f"][j]);
     g.beginPath();g.fillStyle=flat?color:light;g.arc(x,y,r,0,2*Math.PI);g.strokeStyle="#fff";g.lineWidth=2.1;g.stroke();g.fill();
   });
   }
   ctl.value=Math.round(clock*1e5);ctl.setAttribute("aria-valuetext",(clock*100).toFixed(1)+" percent");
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
   track=lay=null;film.style.visibility="hidden";g.clearRect(0,0,c.width,c.height);still.src=base+"orbits/"+name+".svg?v="+rev;still.hidden=false;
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
