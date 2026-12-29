/* Conceptual map, not proof dependencies. The orbit inset comes from
 * the projection of three simultaneous tracks of S1367. */
(function(){
"use strict";
const TAU=2*Math.PI, {sin,cos,exp,pow,abs,floor,max,min,sqrt,hypot}=Math;
const ink="#1c252a", blue="#305fbd",grey="#76838c";
function ease(a,b,x){
 const z=min(1,max(0,(x-a)/(b-a)));
 return z*z*(3-2*z);
}
function plate(c,track){
 const g=c.getContext("2d",{alpha:false});
 const w=720,h=498;
 function fit(){
   let d=min(2.4,window.devicePixelRatio||1);
   c.width=Math.round(d*c.clientWidth);c.height=Math.round(d*c.clientHeight);
   g.setTransform(c.width/w,0,0,c.height/h,0,0);
 }
 fit();
 const map=[[145,192],[399,120],[559,319],[244,351]];
 const path=(a,color,width,opacity,dash=[])=>{
   if(opacity<.002||!a.length)return;
   g.globalAlpha=min(1,opacity);g.strokeStyle=color;g.lineWidth=width;
   g.setLineDash(dash);g.lineCap="round";g.lineJoin="round";
   g.beginPath();for(let i=0;i<a.length;i++)g.lineTo(a[i][0],a[i][1]);g.stroke();g.setLineDash([]);
 };
 const disc=(x,y,r,color,a=1)=>{
   if(r<=0||a<=0)return;
   g.fillStyle=color;g.globalAlpha=min(1,a);
   g.beginPath();g.arc(x,y,r,0,TAU);g.fill();
 };
 function field(u,v,phase){
   const d=(v-275)/280, x=360+(u-360)*(1+.185*d)+.27*(v-245);
   const D=x-308+v*.33;
   const z=88*exp(-((x-401)**2/21940+(v-212)**2/8830))+
     48*exp(-((x-120)**2/9821+(v-247)**2/7860))+
     41*exp(-((x-580)**2/11234+(v-374)**2/2866))+
     29*exp(-((x-251)**2/12214+(v-388)**2/3794))-
     17*exp(-((x-348)**2/4000+(v-332)**2/2529));
   const s=sin(.0155*D-.019*v+phase);
   const q=(x+.47*v-1060*phase/TAU+130);
   const signal=exp(-q*q/10524)*ease(0,.9,phase)*ease(TAU,TAU-.85,phase);
   const y=v-z+8.5*s+9*cos(x*.024+v*.011-phase)-19*signal;
   const r=((x-364)/377)**2+((y-259)/254)**2;
   return [x,y,ease(1,.5,r),z,signal];
 }
 const arr=(n,fn)=>Array.from({length:n},(_,i)=>fn(i));
 const cell=(x,y)=>[(x-y)*13,(x+y)*6.9];
 function grid(t,a){
   for(let j=-2;j<=2;++j)for(let i=-2;i<=2;++i){
     let [x,y]=cell(i,j),z=3*sin(.81*(i+j)+t)*a;
     let quad=arr(5,k=>{let [u,v]=cell([-.5,.5,.5,-.5,-.5][k],[.5,.5,-.5,-.5,.5][k]);return [x+u,y+v-z]});
     path(quad,ink,.76,a*.93);disc(x,y-z,1.27,ink,a);
   }
 }
 function graph(t,a){
   const pts=[[-42,-6],[-11,-36],[30,-25],[47,10],[10,37],[-29,27],[-2,0]];
   const p=pts.map(([x,y],i)=>[x+2*sin(t+i),y+1.6*cos(t+i)]);
   for(let i=0;i<6;i++){
     path([p[i],p[(i+1)%6]],ink,1.24,.87*a);
     path([p[i],p[6]],ink,.85,.86*a)
   }
   path([p[0],p[2],p[4],p[0]],ink,.7,.62*a);
   p.forEach(([x,y],i)=>{disc(x,y,5,'#fff',a);disc(x,y,i===6?4.8:3.25,ink,a)});
 }
 function walk(t,a){
   const n=16;
   let q=arr(n,i=>{let l=TAU*i/n-.7;return [45*cos(l),29*sin(l)]});
   const curve=arr(61,i=>[45*cos(i*TAU/60),29*sin(i*TAU/60)]);
   path(curve,ink,.84,a);
   let seq=arr(16,i=>q[(i*(i+1)/2)%n]);
   path(seq,ink,.92,.82*a);
   for(let i=0;i<n;i++)disc(q[i][0],q[i][1],seq.includes(q[i])?2.5:1.4,ink,a);
 }
 function braid(t,a){
   g.rotate(-.08+.05*sin(t));g.scale(1.03,1.03);
   track.forEach((l,i)=>{
     const k=[blue,'#141a23','#5e6b7d'][i];
     path(l,k,.95,[.82,.72,.65][i]*a);
     let [x,y]=l[Math.floor((l.length-1)*(.5-.5*cos(t)))];
     disc(x,y,3.5,'#fff',a);disc(x,y,2.34,k,a)
   })
 }
 const motifs=[grid,braid,graph,walk];
 const nodes=[[106,322],[156,321],[203,285],[294,223],[382,226],[443,262],[489,263],[572,192],[625,193]];
 function stroke(p,t,along,focus){
   let samples=[],total=0;
   for(let j=0;j<p.length-1;j++){
     let [x,y]=p[j],[X,Y]=p[j+1];
     for(let i=0;i<65;i++){
       const f=i/65,m=f*f*(3-2*f),px=x+f*(X-x),py=y+(Y-y)*m+sin(f*Math.PI)*(1.22*sin(t+px*.013));
       if(samples.length)total+=hypot(samples.at(-1)[0]-px,samples.at(-1)[1]-py);
       samples.push([px,py,total])
     }
   }
   path(samples,ink,.72,.36,[1,4]);
   let q=samples.filter(x=>x[2]<=total*along);
   path(q,focus?blue:ink,focus?1.33:.89,focus?.76:.78);
   for (let i=0;i<p.length;i++) {
     const filled=i/(p.length-1)<=along;
     disc(p[i][0],p[i][1],filled?3.25:2.1,filled&&focus?blue:ink,filled?1:.4)
     if(filled)disc(p[i][0],p[i][1],1.15,"white")
   }
   if(along>.001&&along<.999&&q.length){
     const [x,y]=q.at(-1);disc(x,y,7,blue,.10);disc(x,y,3,blue)
   }
 }
 function draw(f,hit=-1){
   let t=f*TAU;
   g.globalAlpha=1;g.fillStyle="white";g.fillRect(0,0,w,h);
   const high=c.clientWidth>530,dr=high?.92:1.35;
   const fieldSteps=high?8:10;
   const piles=arr(20,()=>[]);
   for(let v=35;v<530;v+=fieldSteps*.77){
     let contour=[];
     for(let u=-30;u<805;u+=fieldSteps*1.14){
       const p=field(u,v,t),[x,y,q,z,signal]=p;
       if(q<=0)continue;
       let a=q*(.31+.0048*z+.26*signal);
       const r=(.57+v*.00097+signal*.34)*dr;
       let j=Math.floor(min(19,a*20));
       piles[j].push([x,y,r]);
       if(q>.32)contour.push(p)
     }
     if(contour.length&&v>=137&&v<370)path(contour,'#6d7b8a',.52,.135)
   }
   for(let j=0;j<piles.length;j++){
      g.globalAlpha=(j+.5)/20;g.fillStyle="#4e5c69";g.beginPath();
      for(const [x,y,r] of piles[j]){g.moveTo(x+r,y);g.arc(x,y,r,0,TAU)}
      g.fill()
   }
   const stage=(start,end)=>ease(start,end,f)*ease(1,.855,f);
   stroke(nodes,t,.1+.90*stage(.135,.68),false);
   const forks=[[nodes[2],[183,261],[173,225]],[nodes[3],[354,184],[393,149]],[nodes[5],[494,278],[517,301]],[nodes[2],[202,325],[213,348]]];
   const starts=[.48,.31,.60,.4];
   map.forEach(([x,y],i)=>{
     let d=stage(starts[i]-.12,starts[i]+.08);
     stroke(forks[i],t,hit===i?1:d,hit===i||i===1);
     const size=i===1?115:80;
     g.save();g.translate(x,y+3.2*sin(t+i));
     const a=hit===i?1:.36+.64*stage(starts[i]-.025,starts[i]+.11);
     const fog=g.createRadialGradient(0,0,0,0,0,size);
     fog.addColorStop(0,"#fff");fog.addColorStop(.6,"#ffffffdf");fog.addColorStop(1,"#ffffff00");
     g.fillStyle=fog;g.globalAlpha=.93;g.fillRect(-size,-size,2*size,2*size);
     let k=.87+.13*a+(hit===i?.125:0);
     g.scale(k,k);motifs[i](t,a);
     g.restore()
   })
 }
 return {fit,draw};
}
window.drawPlate=plate;
const c=document.querySelector('#terrain');
if(!c)return;
const main=c.parentElement,root=document.body.dataset;
fetch(root.base+'data/contour.json?v='+root.release).then(r=>r.json()).then(({paths})=>{
 const {fit,draw}=plate(c,paths);
 let shown=true, moving=!matchMedia("(prefers-reduced-motion: reduce)").matches;
 let hit=-1,p=.73,last=0,handle;
 function redraw(){
    draw(p,hit)
 }
 function tick(time){
   if(!moving||!shown)return;
   if(time-last>=33){p=(p+min(90,time-last)/10000)%1;last=time;redraw()}
   handle=requestAnimationFrame(tick)
 }
 const btn=document.querySelector("#map-toggle");
 function sync(){
   btn.setAttribute("aria-pressed",String(!moving));
   cancelAnimationFrame(handle);
   if(moving&&shown)handle=requestAnimationFrame(tick);
   redraw()
 }
 new IntersectionObserver(e=>{shown=e[0].isIntersecting;sync()}).observe(c);
 new ResizeObserver(()=>{fit();redraw()}).observe(c);
 btn.addEventListener("click",()=>{moving=!moving;sync()});
 main.querySelectorAll("a").forEach((a,i)=>{
   for(const e of ["pointerenter","focus"])a.addEventListener(e,()=>{hit=i;redraw()});
   for(const e of ["pointerleave","blur"])a.addEventListener(e,()=>{hit=-1;redraw()});
 });
 sync();main.classList.add("ready");
});
})();
