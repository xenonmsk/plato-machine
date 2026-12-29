/*
 * Plato machine · Three bodies on a plane
 * A reversible, deterministic studio rendering for uniformly or adaptively
 * sampled paths. No solver or independent animation clock. Orbital samples
 * alone determine all three centres and the spine of every filament.
 * Track width, brush grains, orthographic camera, light and sphere radii
 * are display choices and do not encode distance from the orbital plane.
 */
(() => {
  'use strict';
  const { PI, sin, cos, min, max, sqrt, abs, hypot, exp, atan2, floor } = Math;
  const tau = 2 * PI;
  const mix = (a, b, t) => a + (b - a) * t;
  const clamp = x => max(0, min(x, 1));
  const step = (a,b,t) => { const q=clamp((t-a)/(b-a)); return q*q*(3-2*q); };
  const fract = t => t - floor(t);
  const palette = [
    { edge:[20,57,129], mid:[65,130,221], lit:[154,208,255], wave:'#3278d0', mist:'#79b4ff' },
    { edge:[141,44,28], mid:[242,108,75], lit:[255,194,150], wave:'#dc6444', mist:'#ff9875' },
    { edge:[8,79,83], mid:[47,167,145], lit:[143,238,217], wave:'#169683', mist:'#65d0bd' }
  ];
  const surface=(w,h=w)=>{
    const c=document.createElement('canvas');
    c.width=Math.ceil(w);c.height=Math.ceil(h);
    return c;
  };
  function lower(a, value) {
    let lo=0, hi=a.length-1;
    while(lo+1<hi){
      const m=(lo+hi)>>>1;
      if(a[m]<=value)lo=m;else hi=m;
    }
    return lo;
  }
  // The pigment controls refracted body light. The bright upper strip is
  // a soft rectangular source reflected in the curved dielectric surface.
  function sphere({edge,mid,lit}) {
    const n=128,c=surface(n),g=c.getContext('2d'),img=g.createImageData(n,n);
    for(let i=0;i<n*n;i++){
      const x=(i%n+.5)*2/n-1,y=(floor(i/n)+.5)*2/n-1;
      const r2=x*x+y*y,r=sqrt(r2);
      if(r>=1)continue;
      const z=sqrt(1-r2);
      const lp=-.52*x-.74*y+.418*z;
      const tangent=.812*x-.583*y;
      const lobe=-.58*x-.815*y;
      const windowX=2*z*(.856*x-.517*y), windowY=2*z*(.517*x+.856*y);
      const windowZ=2*z*z-1;
      const soft=(x,s)=>exp(-x*x/(s*s));
      const cap=step(-.97,-.90,windowY)*step(-.42,-.54,windowY)*
        step(.64,.49,abs(windowX+.04))*step(-.15,.2,windowZ);
      const secondary=soft(windowX+.89,.075)*step(-.16,.08,windowZ)*soft(windowY-.10,.75);
      const spread=soft(lp-.91,.19)*.24;
      const gleam=soft(lp-1,.014)*.51 + soft(windowX+.39,.064)*soft(windowY+.81,.08)*step(0,.35,windowZ);
      const horizon=soft(windowY-.20,.31)*step(-.5,.14,windowZ);
      const caustic=soft(lobe+.715-.6*tangent*tangent,.20)*soft(tangent,.66)*step(.99,.80,r);
      const rim=soft(r-.947,.028)*(.52+.38*lp);
      const dark=clamp(.14+.27*r2+.54*horizon+.27*soft(r-.85,.14)-.15*lp);
      const sheen=clamp(.20+.41*lp+.88*caustic);
      const lights=clamp(.67*cap+.47*secondary+spread+gleam+.38*caustic+rim);
      for(let j=0;j<3;j++){
        const pigment=mix(mix(mid[j],edge[j],dark),lit[j],sheen);
        const shade=pigment*(1-.38*step(.958,1,r));
        img.data[4*i+j]=mix(shade,255,lights);
      }
      img.data[4*i+3]=255*step(1,.987,r);
    }
    g.putImageData(img,0,0);
    return c;
  }
  function wash(ctx,x,y,w,h,color,a) {
    ctx.save();ctx.translate(x,y);ctx.scale(w,h);
    const f=ctx.createRadialGradient(0,0,0,0,0,1);
    f.addColorStop(0,color);f.addColorStop(1,color+'00');
    ctx.globalAlpha=a;ctx.fillStyle=f;ctx.fillRect(-1,-1,2,2);
    ctx.restore();
  }
  function pathOf(samples,k,scale,cx,cy) {
    const n=samples.length, X=new Float64Array(n),Y=new Float64Array(n),D=new Float64Array(n);
    let half=0;
    for(let i=0;i<n;i++){
      const s=samples[i];X[i]=(s[1+2*k]-cx)*scale;Y[i]=(cy-s[2+2*k])*scale;
      if(i)D[i]=D[i-1]+hypot(X[i]-X[i-1],Y[i]-Y[i-1]);
      if(s[0]<=.5)half=i;
    }
    const length=D[n-1];
    // Evaluate on the very same polyline used for the body interpolation.
    const at=d=>{
      d=d-length*floor(d/length);
      const i=lower(D,d),dx=X[i+1]-X[i],dy=Y[i+1]-Y[i],l=D[i+1]-D[i];
      const t=l?(d-D[i])/l:0;
      return {x:X[i]+dx*t,y:Y[i]+dy*t,nx:l?-dy/l:0,ny:l?dx/l:0};
    };
    return {X,Y,D,length,at,half};
  }

  // Render the outbound half only. Every input here is a brake orbit: the
  // return retraces the same planar curve. Plate grains have fixed positions.
  function plateLayer(g,path,ink,k,unit) {
    const {X,Y,D,at,half}=path, length=D[half];
    const fine=max(.7,1/unit);
    const density=clamp(5000/length);
    g.save();g.lineJoin='round';g.lineCap='round';
    g.beginPath();g.moveTo(X[0],Y[0]);
    for(let i=1;i<=half;i++)g.lineTo(X[i],Y[i]);
    const coat=(width,color,alpha)=>{
      g.lineWidth=width;g.strokeStyle=color;g.globalAlpha=alpha*density**.65;g.stroke()
    };
    coat(15,ink.mist,.036);coat(8,ink.mist,.066);
    coat(3.4,ink.mist,.17);coat(.96*fine**.5,ink.wave,.64);
    // Hair-thin highlights follow the Frenet normal of the same samples.
    // Clip their width near sharp turns and braking cusps.
    for(const side of [-1,1]) {
      g.beginPath();
      for(let d=0;d<length;d+=2.2){
        const {x,y,nx,ny}=at(d);
        const r=(1.6+1.3*sin(.021*d+side*1.08))*
          step(0,8,min(d,length-d))*side;
        g.lineTo(x+r*nx,y+r*ny);
      }
      coat(.58*fine,side<0?'#fff':ink.wave,side<0?.98:.19);
    }
    let seed=132721+2011*k;
    const rand=()=>((seed=Math.imul(1664525,seed)+1013904223>>>0)/4294967296);
    const count=min(20000,floor(length*3.3))*min(unit+.12,1);
    for(let layer=0;layer<3;layer++){
      g.fillStyle=layer===2?'#fff':ink.wave;
      g.globalAlpha=[.26,.38,.87][layer]*density**.34;
      const n=count*[.67,.22,.11][layer];
      for(let i=0;i<n;i++){
        const d=rand()*length;
        const p=at(d);
        const breadth=(1.1+.9*sin(.019*d+.6*k));
        const dist=(rand()+rand()+rand()-1.5)*breadth*(layer===0?7:3);
        const x=p.x+p.nx*dist,y=p.y+p.ny*dist;
        const r=(layer===1?.83:.61)*(.43+rand()*.81)*fine**.44;
        g.fillRect(x-r,y-r,1.75*r,1.75*r);
      }
    }
    g.restore();
  }

  // A streak is measured by arclength, and capped in physical time.
  // Near a brake it naturally vanishes, with no discontinuous change of side.
  function wake(g, path, ink, now, prev, phase, body, size) {
    const {at}=path;
    const span=min(219,now-prev);
    if(span<.3)return;
    const n=80;
    const wave=phase*tau;
    const chain=[];
    let x=0,y=0;
    for(let i=0;i<=n;i++){
      const a=i/n,p=at(now-span*(1-a));
      // Average neighbouring normals to avoid cusp extension at a stop.
      if(!i){x=p.nx;y=p.ny}
      x=mix(x,p.nx,.36);y=mix(y,p.ny,.36);
      const spread=step(0,.26,a)*(1-.68*step(.52,1,a))*min(1,span/90);
      chain.push({x:p.x,y:p.y,nx:x*spread,ny:y*spread,a});
    }
    g.save();g.lineCap='round';g.lineJoin='round';
    for(let l=0;l<4;l++){
      const color=[ink.mist,ink.mist,ink.wave,'#fff'][l];
      const width=[24,12,4.7,1.13][l];
      g.strokeStyle=color;
      for(let i=0;i<n;i+=5){
        const a=(i+3)/n;
        g.globalAlpha=[.08,.20,.68,.86][l]*(a**1.33);
        g.lineWidth=(.25+.75*a)*width*size;
        g.beginPath();
        for(let j=i;j<=i+5;j++)g.lineTo(chain[j].x,chain[j].y);
        g.stroke();
      }
    }
    for(let i=0;i<13;i++){
      g.lineWidth=(i%3===1?.82:.55)*size;
      g.strokeStyle=i%3===1?'#fff':ink.wave;
      g.globalAlpha=i%3===1?.81:.30;
      g.beginPath();
      for(const p of chain){
        const s=(i-6)*1.75+3.2*sin(p.a*9.4+.17*i+wave*3+body);
        g.lineTo(p.x+p.nx*s,p.y+p.ny*s);
      }
      g.stroke();
    }
    // Stable, advected sample texture. Periodic integer frequencies ensure
    // a still frame sampled through the scrubber always reproduces exactly.
    for(let pass=0;pass<4;pass++){
      g.fillStyle=[ink.wave,ink.mist,ink.wave,'#fff'][pass];
      g.globalAlpha=[.33,.6,.58,.9][pass];
      for(let i=0;i<126;i++) {
        const j=i*4+pass;
        const f=(j*.61803399)%1;
        const a=fract((j*.56984029)+phase*(1+pass));
        const p=chain[floor(n*a)],q=chain[floor(n*a)+1],v=fract(n*a);
        const s=(f-.5)*(pass===0?46:25)+3*sin(a*8+.038*j+wave*3);
        const x=mix(p.x,q.x,v)+mix(p.nx,q.nx,v)*s;
        const y=mix(p.y,q.y,v)+mix(p.ny,q.ny,v)*s;
        const r=(.38+.96*fract(j*.46871))*step(0,.23,a)*step(1,.93,a)*size;
        g.fillRect(x-r,y-r,1.75*r,1.75*r);
      }
    }
    g.restore();
  }
  window.createOrbitCinema=function createOrbitCinema(canvas){
    const g=canvas.getContext('2d');
    if(!g)throw Error('2D canvas unavailable');
    let samples,box,paths,plate,times,w=0,h=0,px=1,unit=1;
    let phase=0,dead=false;
    const marbles=palette.map(sphere);
    const lookup=t=>{
      const i=lower(times,t), len=times[i+1]-times[i];
      return [i,len?(t-times[i])/len:0];
    };
    function resize(){
      if(dead||!samples)return;
      const W=canvas.clientWidth,H=canvas.clientHeight;
      if(!W||!H)return;
      w=W;h=H;
      px=min(2.25,window.devicePixelRatio||1,Math.sqrt(2400000/(W*H)));
      unit=min(1.6,max(.46,min(w/600,h/389)));
      canvas.width=Math.round(w*px);canvas.height=Math.round(h*px);
      plate=surface(canvas.width,canvas.height);
      const pg=plate.getContext('2d');
      pg.setTransform(px*unit,0,0,px*unit,w*px/2,h*px/2);
      const [x0,y0,x1,y1]=box;
      const scale=min((w/unit-52)/(x1-x0),(h/unit-56)/(y1-y0));
      paths=palette.map((ink,k)=>pathOf(samples,k,scale,(x0+x1)/2,(y0+y1)/2));
      paths.forEach((track,k)=>plateLayer(pg,track,palette[k],k,unit));
      draw(phase);
    }
    function setTrack(dto,values,bounds){
      if(dead)return;
      if(!values||values.length<3||!bounds||bounds[0]>=bounds[2]||bounds[1]>=bounds[3])return;
      samples=values;box=bounds;times=Float64Array.from(samples,v=>v[0]);
      resize();
    }
    function draw(t){
      if(dead||!plate||!Number.isFinite(t))return;
      t=phase=fract(t);
      const angle=tau*t;
      g.setTransform(1,0,0,1,0,0);g.clearRect(0,0,canvas.width,canvas.height);
      g.save();g.translate(px*w/2,px*h/2);
      // A slow orthographic dolly over the physical plane, with a very small
      // roll. The same similarity applies to the tracks and all three centres.
      const q=1+.014*sin(angle*2);
      g.rotate(.022*sin(angle));
      g.scale(q,q);
      g.imageSmoothingEnabled=true;g.imageSmoothingQuality='medium';
      g.drawImage(plate,-canvas.width/2,-canvas.height/2);
      g.scale(px*unit,px*unit);
      const [i,u]=lookup(t),[j,v]=lookup(fract(t-.051));
      const centres=paths.map(({X,Y,D,length})=>({
        x:mix(X[i],X[i+1],u),y:mix(Y[i],Y[i+1],u),
        d:mix(D[i],D[i+1],u),p:mix(D[j],D[j+1],v)-(t<.051?length:0)
      }));
      const size=min(1.28,1/unit**.27);
      centres.forEach(({d,p},k)=>wake(g,paths[k],palette[k],d,p,t,k,size));
      for(const p of centres) {
        const distance=min(...centres.map(a=>a===p?Infinity:hypot(a.x-p.x,a.y-p.y)));
        p.r=size*mix(7,15.5,step(2,43,distance/size));
      }
      centres.forEach(({x,y,r},k)=>{
        const ink=palette[k];
        wash(g,x+.2*r,y+.72*r,r*1.54,.67*r,'#1a283a',.20);
        wash(g,x,y+r*.86,r*.87,.31*r,'#0e1822',.29);
        wash(g,x+.35*r,y+.89*r,1.1*r,.37*r,ink.wave,.48);
        wash(g,x,y,r*1.42,r*1.42,'#ffffff',.69);
      });
      centres.forEach(({x,y,r},k)=>{
        g.drawImage(marbles[k],x-r,y-r,2*r,2*r);
      });
      g.restore();
    }
    function dispose(){
      dead=true;
      if(plate)plate.width=plate.height=0;
      marbles.forEach(c=>{c.width=c.height=0});
      samples=paths=times=box=plate=null;
      g.clearRect(0,0,canvas.width,canvas.height);
    }
    return {setTrack,draw,resize,dispose};
  };
})();
