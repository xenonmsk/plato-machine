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
  const { PI, sin, cos, min, max, sqrt, abs, hypot, exp, floor } = Math;
  const tau = 2 * PI;
  const mix = (a, b, t) => a + (b - a) * t;
  const clamp = x => max(0, min(x, 1));
  const step = (a,b,t) => { const q=clamp((t-a)/(b-a)); return q*q*(3-2*q); };
  const fract = t => t - floor(t);
  const palette = [
    { tint:[.48,.71,1.0], wave:'#516eaa', mist:'#a9b6ce' },
    { tint:[1.0,.64,.46], wave:'#c67450', mist:'#d5b4aa' },
    { tint:[.56,.79,.76], wave:'#47776d', mist:'#b7c4bb' }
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
  function sphere({tint}) {
    // Precompute the spherical normal field, a dielectric coat and an
    // illuminated ceramic core in linear light. No external environment texture.
    const n=192,c=surface(n),g=c.getContext('2d'),img=g.createImageData(n,n);
    const soft=(x,s)=>exp(-x*x/(s*s));
    for(let i=0;i<n*n;i++){
      const x=(i%n+.5)*2/n-1,y=(floor(i/n)+.5)*2/n-1;
      const r=hypot(x,y);
      if(r>=1)continue;
      const z=sqrt(1-r*r), nd=-.49*x-.79*y+.38*z;
      const u=2*z*(.913*x-.408*y),v=2*z*(.408*x+.913*y),w=2*z*z-1;
      const eta=.685, beta=2*(Math.asin(r)-Math.asin(eta*r));
      const refr=sin(beta)/r;
      const env=soft(v-.1,.29)*step(-.72,.36,w);
      const rim=soft(.98-r,.009);
      const glint=soft(u+.39,.16)*soft(v+.76,.069)*step(-.1,.23,w);
      const window=soft(v+.667,.155)*soft(u+.26,.55)*step(-.08,.25,w);
      const key=soft(nd-.999,.087);
      const edge=soft(r-.954,.028);
      const band=soft(r-.86,.064)*(.7+.28*x+.28*y);
      const haze=(.7+.3*nd)*(.10+.80*max(0,(nd+.5)/1.5)**1.9);
      const optical=soft(refr*(.56*x+.828*y)-.80,.119)*soft(.828*x-.56*y,.53);
      const ice=.025+.975*(1-z)**4;
      const melt=step(.82,.95,r);
      for(let j=0;j<3;j++){
        let tone=(.143+.83*haze+.29*max(0,y)**2)*(1-.54*env)*(1-.48*band);
        tone*=mix(tint[j]**1.5,1,.12+.72*max(0,nd));
        tone+=.47*optical*tint[j]+.34*window+.24*glint+.18*key;
        tone=mix(tone,.13+.63*(.5+.5*nd),ice)+.4*band*tint[j]-.07*edge;
        tone+=.44*rim+.04*melt+.085*soft(u+.87,.065)*max(0,.5+w);
        img.data[4*i+j]=255*clamp(tone)**.46;
      }
      img.data[4*i+3]=255*clamp((1-r)*n/2);
    }
    g.putImageData(img,0,0);return c;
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
  function plateLayer(g,path,ink,k,unit){
    const {X,Y,D,half,at}=path,L=D[half],f=max(.7,1/unit),q=min(1,4000/L);
    g.save();g.lineCap='round';g.lineJoin='round';
    g.beginPath();for(let i=0;i<=half;i++)g.lineTo(X[i],Y[i]);
    g.globalAlpha=.045*q;g.strokeStyle='#8c9aa5';g.lineWidth=4;g.stroke();
    g.globalAlpha=.40*sqrt(q);g.strokeStyle='#626d78';g.lineWidth=.65*f;g.stroke();
    g.restore();
  }
  function wake(g,path,ink,now,prev,phase,body,size){
    const n=122,ds=now-prev;
    if(ds<.08)return;
    let chain=[];
    for(let i=0;i<=n;i++)chain.push(path.at(mix(prev,now,i/n)));
    g.save();g.lineCap='round';
    for(let j=-3;j<=3;j++){
      g.strokeStyle=j===0?ink.wave:j%2===0?'#64748a':ink.wave;
      g.lineWidth=(j===0?1.06:.39)*size;
      for(let i=0;i<120;i+=10){
        const a=i/120;g.globalAlpha=(.12+.35*a)*step(0,.35,a)*(1-.092*abs(j));
        g.beginPath();
        for(let m=i;m<=i+10;m++){
          const p=chain[m],l=m/n,s=size*j*sin(Math.PI*l)*(.64+.45*cos(phase*tau*2+2*l+body));
          g.lineTo(p.x+p.nx*s,p.y+p.ny*s);
        }
        g.stroke()
      }
    }
    g.restore()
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
      if(W<48||H<48)return;
      const ratio=min(2.25,window.devicePixelRatio||1,Math.sqrt(2400000/(W*H)));
      if(plate && w===W && h===H && px===ratio &&
        canvas.width===Math.round(w*px) && canvas.height===Math.round(h*px))return;
      w=W;h=H;px=ratio;
      unit=min(1.6,max(.46,min(w/600,h/389)));
      canvas.width=Math.round(w*px);canvas.height=Math.round(h*px);
      if(plate)plate.width=plate.height=0;
      plate=surface(canvas.width,canvas.height);
      const pg=plate.getContext('2d');
      pg.setTransform(px*unit,0,0,px*unit,w*px/2,h*px/2);
      const [x0,y0,x1,y1]=box;
      const scale=min((w/unit-62)/(x1-x0),(h/unit-66)/(y1-y0));
      paths=palette.map((ink,k)=>pathOf(samples,k,scale,(x0+x1)/2,(y0+y1)/2));
      paths.forEach((track,k)=>plateLayer(pg,track,palette[k],k,unit));
      draw(phase);
    }
    function setTrack(dto,values,bounds){
      if(dead)return;
      if(!values||values.length<3||!bounds||bounds[0]>=bounds[2]||bounds[1]>=bounds[3])return;
      // Reusing the same samples is common when the atlas changes display mode.
      if(samples===values && box===bounds && plate){resize();return;}
      if(plate)plate.width=plate.height=0;
      plate=null;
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
      const q=1+.04*sin(angle*2);
      g.rotate(.066*sin(angle));
      g.transform(q,0,.094*sin(angle),q*(.955+.045*cos(angle)),0,0);
      g.imageSmoothingEnabled=true;g.imageSmoothingQuality='medium';
      g.drawImage(plate,-canvas.width/2,-canvas.height/2);
      g.scale(px*unit,px*unit);
      const [i,u]=lookup(t),[j,v]=lookup(fract(t-.012));
      const centres=paths.map(({X,Y,D,length})=>({
        x:mix(X[i],X[i+1],u),y:mix(Y[i],Y[i+1],u),
        d:mix(D[i],D[i+1],u),p:mix(D[j],D[j+1],v)-(t<.012?length:0)
      }));
      const size=min(1.28,1/unit**.27);
      centres.forEach(({d,p},k)=>wake(g,paths[k],palette[k],d,p,t,k,size));
      for(const p of centres) {
        const distance=min(...centres.map(a=>a===p?Infinity:hypot(a.x-p.x,a.y-p.y)));
        p.r=size*mix(5.5,14.7,step(2,50,distance/size));
      }
      centres.forEach(({x,y,r},k)=>{
        const ink=palette[k];
        wash(g,x+.2*r,y+.72*r,r*2.3,1.37*r,'#1a283a',.185);
        wash(g,x,y+r*1.02,r*1.01,.46*r,'#0e1822',.22);
        wash(g,x+.35*r,y+.89*r,1.1*r,.37*r,ink.wave,.18);
        wash(g,x,y,r*1.42,r*1.42,'#ffffff',.69);
      });
      centres.forEach(({x,y,r},k)=>{
        g.save();
        g.translate(x,y);
        // Subtle drift in the reflected light as the body crosses the studio.
        g.rotate(.14*sin(angle)+.00034*x-.0004*y);
        g.drawImage(marbles[k],-r,-r,2*r,2*r);
        g.restore();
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
