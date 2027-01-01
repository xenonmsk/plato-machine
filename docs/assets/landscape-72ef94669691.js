/* The equal-mass three-body rest surface, E=-1. See /three-body/#map. */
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
    const lattice=Array.from({length:m},(_,j)=>Array.from({length:n},(_,i)=>{
      const x=8.6*(i/(n-1)-.5),y=5.8*(j/(m-1)-.5);
      const z=1/(.5+1/Math.hypot(x+1,y)+1/Math.hypot(x-1,y));
      return [x,y,z]
    }));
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
      // Let q1=(-r,0), q2=(r,0), q3=r(x,y), up to translation.
      // With G=m_i=1 and K=0, the potential energy is -1. Plot z=1/r.
      // Grid spacing avoids the two punctures. The heights never depend on time.
      const t=tau*f,theta=-.33+.095*sin(t)+.025*hint,ct=cos(theta),st=sin(theta);
      const X=compact?687:761,Y=compact?215:213,k=compact?134:114;
      const pitch=.47+.034*cos(t)+.014*tilt,vertical=compact?291:332;
      const dotColor='#2d394b',wire='#46546d';
      function project(x,y,z,a){
        a[0]=X+k*(ct*x-st*y);
        a[1]=Y+k*pitch*(st*x+ct*y)+vertical*(z-.4);
        a[2]=x;
        return a;
      }
      fill(X,Y+28,416,236,'166,184,212',.123);
      for(let j=0;j<m;j++){
        for(let i=0;i<n;i++){
          const q=lattice[j][i];
          project(q[0],q[1],q[2],rows[j][i]);
        }
      }
      for(let j=0;j<m-1;j++){
        const row=rows[j],next=rows[j+1];
        c.beginPath();
        for(let i=0;i<n;i++)c.lineTo(row[i][0],row[i][1]);
        for(let i=n-1;i>=0;i--)c.lineTo(next[i][0],next[i][1]);
        c.closePath();
        c.fillStyle='#a6b4c9';c.globalAlpha=.057;
        c.fill();
      }
      for(let i=0;i<n;i++){
        let col=rows.map(r=>r[i]);
        line(col,.44,wire,.13+.10*gauss(col[0][2],1.9));
      }
      for(let j=0;j<m;j++){
        const row=rows[j],y=lattice[j][0][1],depth=gauss(y,1.27);
        if(2*j===m-1){
          // In the collinear slice never join across a binary collision.
          let start=0;
          for(let i=1;i<n;i++){
            if((Math.abs(row[i][2])-1)*(Math.abs(row[i-1][2])-1)<0){
              line(row,.48,wire,.082+.195*depth,start,i);start=i;
            }
          }
          line(row,.48,wire,.082+.195*depth,start);
        }else line(row,.48,wire,.082+.195*depth);
        c.fillStyle=dotColor;c.beginPath();
        for(const [x,v,q] of row){
          const size=(.46+.61*depth)*(.60+.40*gauss(q,2.4));
          c.moveTo(x+size,v);c.arc(x,v,size,0,tau);
        }
        c.globalAlpha=.14+.36*depth;c.fill();
      }
      // In elliptic coordinates the contour r=5/2 satisfies xi^2-xi=eta^2.
      // Both lobes pass through the collinear central configuration.
      function level(angle){
        const eta=sin(angle),xi=(1+sqrt(1+4*eta*eta))/2;
        return project(eta*xi,eta*cos(angle)*sqrt(1+1/xi),.4,[]);
      }
      const loop=Array.from({length:385},(_,i)=>level(tau*i/384));
      line(loop,2.7,'#fff',.82);line(loop,1.08,'#415773',.83);
      for(let i=0;i<20;i++){
        let a=t-(20-i)*.034;
        line([level(a),level(a+.034)],1.6,'#3a6c9e',.8*(i/20)**1.5)
      }
      let [sx,sy]=level(t);
      c.globalAlpha=1;c.fillStyle='#fff';c.beginPath();c.arc(sx,sy,4.3,0,tau);c.fill();
      c.fillStyle='#45627f';c.beginPath();c.arc(sx,sy,2.95,0,tau);c.fill();
      const bottom=(ch-top)/unit,upper=-top/unit;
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
 const lang=document.documentElement.lang;
 const pauseLabel=btn.getAttribute('aria-label');
 const playLabel=lang==='ru'?'Запустить анимацию карты':lang.startsWith('zh')?'播放地图动画':'Play map animation';
 const media=matchMedia("(prefers-reduced-motion: reduce)");
 let paused=media.matches,visible=false,frame,last=0,f=.38,h=0,v=0,h1=0,v1=0;
 function paint(){render.draw(f,h,v)}
 function animate(time){
   if(!visible||paused||document.hidden)return;
   if(time-last>=32){
     f=(f+Math.min(75,time-last)/26000)%1;last=time;h+=.08*(h1-h);v+=.08*(v1-v);
     paint();
   }
   frame=requestAnimationFrame(animate)
 }
 function update(){
   cancelAnimationFrame(frame);btn.setAttribute('aria-pressed',String(paused));
   btn.setAttribute('aria-label',paused?playLabel:pauseLabel);
   paint();if(!paused&&visible&&!document.hidden)frame=requestAnimationFrame(animate);
 }
 new ResizeObserver(()=>{render.resize();paint()}).observe(c);
 new IntersectionObserver(e=>{visible=e[0].isIntersecting;update()}).observe(c);
 c.addEventListener('pointermove',e=>{
   if(e.pointerType==='mouse'){h1=2*e.offsetX/c.clientWidth-1;v1=2*e.offsetY/c.clientHeight-1}
 });
 c.addEventListener('pointerleave',()=>{h1=v1=0});
 document.addEventListener('visibilitychange',update);
 media.addEventListener('change',()=>{if(media.matches){paused=true;update()}});
 btn.addEventListener('click',()=>{paused=!paused;update()});
 paint();c.classList.add('painted');
})();
