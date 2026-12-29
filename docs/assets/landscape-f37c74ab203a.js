/* A figure for a research laboratory. An abstract ruled surface, not a computed
   orbit, physical observation or graph of logical dependencies. */
(function(){
  'use strict';
  const {sin,cos,pow,PI,exp,abs,sqrt,min,max,floor}=Math, tau=PI*2;
  const gauss=(x,w)=>exp(-x*x/(w*w));
  const ease=x=>min(1,max(0,x));
  function studio(canvas){
    const c=canvas.getContext("2d",{alpha:false});
    let cw,ch,unit,left,top,dpr,compact;
    const n=109,m=59;
    const rows=Array.from({length:m},()=>Array.from({length:n},()=>[0,0,0]));
    function resize(){
      cw=canvas.clientWidth;ch=canvas.clientHeight;
      if(!cw||!ch)return;
      compact=cw<760;
      dpr=min(2,window.devicePixelRatio||1,Math.sqrt(3100000/(cw*ch)));
      canvas.width=Math.round(cw*dpr);canvas.height=Math.round(ch*dpr);
      unit=compact?cw/675:min(cw/1000,ch/424);
      left=cw-unit*(compact?1024:1003);top=ch*.49-222*unit;
      c.setTransform(unit*dpr,0,0,unit*dpr,left*dpr,top*dpr);
    }
    function fill(x,y,w,h,rgb,alpha){
      c.save();c.translate(x,y);c.scale(w,h);
      const a=c.createRadialGradient(0,0,0,0,0,1);
      a.addColorStop(0,'rgba('+rgb+','+alpha+')');a.addColorStop(1,'rgba('+rgb+',0)');
      c.fillStyle=a;c.fillRect(-1,-1,2,2);c.restore()
    }
    function line(points,width,color,alpha,a=0,b=points.length){
      c.beginPath();c.lineWidth=width;c.strokeStyle=color;c.globalAlpha=alpha;
      for(let k=a;k<b;k++)c.lineTo(points[k][0],points[k][1]);c.stroke()
    }
    resize();
    function draw(f,hint=0,tilt=0){
      if(!unit)return;
      c.globalAlpha=1;
      c.fillStyle='white';c.fillRect(-left/unit,-top/unit,cw/unit,ch/unit);
      const t=tau*f,drift=16*sin(t),breath=.4+.6*cos(t);
      const X=791+13*sin(t)+hint*6,Y=190+9*cos(t)+tilt*9;
      const dotColor='#2d394b',wire='#46546d';
      fill(781,223,462,360,'166,184,212',.14);
      fill(567,342,257,94,'104,140,181',.125);
      // Two folds, offset in depth. The angular wave travels once around
      // each circular parameter during a cycle, without a random component.
      for(let j=0;j<m;j++){
        const v=(j/(m-1)-.40)*2.80,vp=max(v,0),vm=max(-v,0);
        const z=sin(2.1*v+t)*11;
        for(let i=0;i<n;i++){
          const u=i/(n-1),a=rows[j][i];
          const x=1080-(1170*(1-u)/(1+.54*u));
          const q=(x-X)/147, node=gauss(q,1.18);
          const b=gauss(x-654+drift,166);
          const y=405+22*cos(.009*x-v+t)+9*sin(x*.014+1.7*v+t);
          const shape=1/(1+exp(-(x-543-drift)/58));
          const F=1/(1+exp(-(x-X-59)/57));
          const ridge=gauss(x-709+drift,154);
          const warp=vm*ridge*54-vp*ridge*83;
          a[0]=x+warp+24*sin(v*1.9+t)*b+v*(x-X)*.19+tilt*8*b;
          a[1]=y*(1-shape)+(Y-55*b+z+(29+21*sin(t))*F+24*node)*shape
             -vm*(34+84*ridge)+vp**1.61*(128+112*shape)
             +v*9*sin(x*.019+t)+19*gauss(x-380,161)*sin(2.7*v+2*t);
          a[2]=x
        }
      }
      // The front-facing contours get thinner towards the far edge.
      for(let j=0;j<m-1;j++){
         const row=rows[j],next=rows[j+1],a=j/(m-1);
         const v=(a-.40)*2.80;
         const shadow=ease(.45+.44*sin(12.4*a-.5*sin(t))-.17*cos(t));
         c.beginPath();
         for(let i=0;i<n;i++)c.lineTo(row[i][0],row[i][1]);
         for(let i=n-1;i>=0;i--)c.lineTo(next[i][0],next[i][1]);
         c.closePath();
         c.fillStyle=v<-.08?'#ffffff':'#95a3b7';c.globalAlpha=v<-.08?.62:.046+.115*shadow;
         c.fill()
      }
      const columns=Array.from({length:n},(_,i)=>rows.map(r=>r[i]));
      for(let i=0;i<n;i++){
        let col=columns[i],x=col[18][0],a=ease((x-206)/391);
        line(col,.45,wire,.024+.165*a);
      }
      for(let j=0;j<m;j++){
        let v=(j/(m-1)-.40)*2.80, row=rows[j];
        let spot=gauss(v,.31),deep=gauss(v,.8);
        line(row,.53,wire,.032+.17*deep+.043*spot);
        if(abs(v)<.12)line(row,.68,'#406190',.25);
      }
      for(let j=0;j<m;j++){
        const v=(j/(m-1)-.40)*2.80;
        const sharp=gauss(v-.12,.63);
        c.fillStyle=v<-.03&&v>-.145?'#2e68aa':dotColor;
        c.beginPath();
        for(const [x,y] of rows[j]){
          const size=(.54+.55*sharp+.56*max(0,v)**2)*(.68+.34*gauss(x-X,294));
          c.moveTo(x+size,y);c.arc(x,y,size,0,tau)
        }
        c.globalAlpha=.066+.595*sharp;c.fill();
      }
      // A lens in the sheet, swept through a family of pinched loops.
      const rim=[];
      for(let j=0;j<=18;j++){
        const v=j/18,r=[];
        for(let k=0;k<=72;k++){
          const a=k*tau/72,s=sin(a*.5),ray=s*s;
          const H=116-247*v+23*sin(t)*v;
          const V=-145+96*v+12*sin(t+.8)*v;
          const x=X+ray*H+sin(a)*V*.186;
          const y=Y+ray*V-sin(a)*H*.148+sin(a)*sin(2*a)*4*(1-v);
          r.push([x,y]);
        }
        rim.push(r);
        line(r,.56,dotColor,.39);
        if(j%2===1){
          c.fillStyle=dotColor;c.globalAlpha=.6;c.beginPath();
          for(let k=3;k<70;k+=6){let [x,y]=r[k];c.moveTo(x+.86,y);c.arc(x,y,.86,0,tau)}
          c.fill()
        }
      }
      for(let k=0;k<=72;k+=4)line(rim.map(r=>r[k]),.46,dotColor,.42);
      fill(X,Y,96,32,'255,255,255',.84);
      const trail=[];
      for(let k=0;k<=150;k++){
         let u=k/150;
         const x=X-875*(1-u);
         const b=ease((x-240)/590);
         const y=423+(Y-423)*(b*b*(3-2*b))+(1-b)*18*sin(x*.013+t)
              +52*gauss(x-X+279,142);
         trail.push([x,y])
      }
      line(trail,1.04,dotColor,.76);
      c.globalAlpha=1;
      const loop=Array.from({length:150},(_,i)=>{
        const a=tau*i/149;
        return [X+55*(1-cos(a))+17*sin(a),Y-21*(1-cos(a))+8*sin(a)]
      });
      line(loop,.91,dotColor,.84);
      let spot=loop[floor(149*f)];
      c.globalAlpha=1;c.fillStyle='#fff';c.beginPath();c.arc(...spot,4.3,0,tau);c.fill();
      c.fillStyle='#526883';c.beginPath();c.arc(...spot,2.7,0,tau);c.fill();
      const bottom=(ch-top)/unit, upper=-top/unit;
      const lambda= 340+180*sin(t);
      fill(lambda+195, 111+22*cos(t),240,115,'255,255,255',.44);
      let fade=c.createLinearGradient(0,upper,0,bottom);
      fade.addColorStop(0,"#ffffffc9");fade.addColorStop(.16,"#ffffff00");
      fade.addColorStop(.73,"#ffffff00");fade.addColorStop(1,"#ffffffa1");c.globalAlpha=1;
      c.fillStyle=fade;c.fillRect(-left/unit,upper,cw/unit,ch/unit);
      const x0=225-left/unit;
      let veil=c.createLinearGradient(x0,0,x0+420,0);
      veil.addColorStop(0,'white');veil.addColorStop(.44,'rgba(255,255,255,.88)');veil.addColorStop(1,'rgba(255,255,255,0)');
      if(!compact){c.fillStyle=veil;c.fillRect(-left/unit,-top/unit,cw/unit,ch/unit)}
    }
    return {draw,resize}
  }
  window.relief=studio;
})();
(()=>{
 const c=document.querySelector("#relief");
 if(!c||!c.getContext("2d"))return;
 const render=window.relief(c), btn=document.querySelector("#still");
 const media=matchMedia("(prefers-reduced-motion: reduce)");
 let paused=media.matches,visible=false,frame,last=0,f=.38,h=0,v=0,h1=0,v1=0;
 function paint(){render.draw(f,h,v)}
 function animate(time){
   if(!visible||paused||document.hidden)return;
   if(time-last>=32){
     f=(f+Math.min(75,time-last)/10000)%1;last=time;h+=.08*(h1-h);v+=.08*(v1-v);
     paint();
   }
   frame=requestAnimationFrame(animate)
 }
 function update(){
   cancelAnimationFrame(frame);btn.setAttribute('aria-pressed',String(paused));
   paint();if(!paused&&visible&&!document.hidden)frame=requestAnimationFrame(animate);
 }
 new ResizeObserver(()=>{render.resize();paint()}).observe(c);
 new IntersectionObserver(e=>{visible=e[0].isIntersecting;update()}).observe(c);
 c.addEventListener('pointermove',e=>{
   if(e.pointerType==='mouse'){h1=2*e.offsetX/c.clientWidth-1;v1=2*e.offsetY/c.clientHeight-1}
 });
 c.addEventListener('pointerleave',()=>{h1=v1=0});
 document.addEventListener('visibilitychange',update);
 media.addEventListener('change',()=>{paused=media.matches;update()});
 btn.addEventListener('click',()=>{paused=!paused;update()});
 paint();c.classList.add('painted');
})();
