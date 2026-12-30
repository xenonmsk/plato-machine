// C3059 exact finite projective modular incidence, first V8 route (Node replay).
function mod(x,p){return ((x%p)+p)%p}
function mul(a,b,p){let c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=(c[i+j]+a[i]*b[j])%p;return c}
function prod(a,p){return a.reduce((f,x)=>mul(f,[mod(x,p),1],p),[1])}
function lag(u,v,p){let sq=x=>mod(x*x,p),m=x=>mod(x,p);return [[9*sq(18*u*u+50*u*v+37*v*v),36*sq(u*u+13*u*v+16*v*v),36*sq(9*u*u+53*u*v+64*v*v),4*sq(3*u*u-25*u*v-48*v*v)].map(m),[0,20*m(u-4*v)*m(11*u+19*v)*m(u+4*v)*m(u+v),36*m(3*u+11*v)*m(7*u+12*v)*m(3*u+4*v)*m(u+v),756*m(u-v)*m(3*u+2*v)*m(u+3*v)*m(u+2*v)].map(m)]}
function squareTester(p){let inv=Array(p),root=Array(p).fill(-1);for(let k=0;k<p;k++)root[k*k%p]=k;for(let k=1;k<p;k++)for(let j=1;j<p;j++)if(k*j%p===1){inv[k]=j;break}
 function test(c){for(let d=4;d>=0;d--){if(c[d]===0)continue;if(d%2||root[c[d]]<0)return false;let u=root[c[d]],r=[0,0,0];r[d/2]=u;for(let k=d/2-1;k>=0;k--){let i=k+d/2,v=0;for(let a=k+1;a<=d/2;a++){let b=i-a;if(b>k&&b<=d/2)v=(v+r[a]*r[b])%p}r[k]=mod((c[i]-v)*inv[2*u%p],p)}
 let q=mul(r,r,p);return c.every((v,i)=>v===q[i])}return true}
 return {root,test}}
function allowed(A,B,p){let {root,test}=squareTester(p),F=prod(B,p),G=prod(A.map(x=>-x),p);let ans=[0,0],w=[];
 let cA=Array.from({length:p},(_,a)=>B.every(b=>root[(a+b)%p]>=0)),cB=Array.from({length:p},(_,b)=>A.every(a=>root[(a+b)%p]>=0));
 for(let q=0;q<=1;q++)for(let a=0;a<p;a++)for(let b=0;b<p;b++){
 if(q?(!cA[a]||!cB[b]):(a===0&&b===0||root[a]<0||root[b]<0))continue;if(root[(a+b)%p]<0)continue;
 let c=Array.from({length:5},(_,i)=>mod(q*(i?F[i-1]-G[i-1]:0)+b*F[i]+a*G[i],p));
 if(test(c)){ans[q]++;if(w.length<3)w.push([q,a,b])}
 }return {ans,w}}
function primes(n){let a=[];for(let p=3;p<=n;p+=2){if(a.every(q=>p%q))a.push(p)}return a}
let P={};for(let p of primes(181)){let rows=[];for(let u=0;u<=p;u++){let [A,B]=lag(u===p?1:u,u===p?0:1,p),v=allowed(A,B,p);if(v.ans.some(Boolean))rows.push(u)}P[p]=rows;}
let ps=Object.keys(P).map(Number).sort((a,b)=>P[a].length/(a+1)-P[b].length/(b+1));
let masks=ps.map(p=>{let allowed=new Set(P[p]);let m=new Uint8Array(p*p);let ls=[];for(let v=0;v<p;v++){let row=[];for(let u=0;u<p;u++){let ok=v===0?(u!==0&&allowed.has(p)):[...allowed].some(r=>r!==p&&r*v%p===u);m[v*p+u]=Number(ok);if(ok)row.push(u)}ls.push(row)}return {p,m,ls}});
let H=20000,counts=Array(ps.length).fill(0),surv=[],norm=(a,p)=>((a%p)+p)%p,gcd=(x,y)=>{x=Math.abs(x);while(y){[x,y]=[y,x%y]}return x};
for(let v=1;v<=H;v++){
 let offsets=masks.map(({p})=>v%p*p), first=masks[0], p=first.p;
 for(let r of first.ls[v%p]){
 let start=-H+norm(r+H,p);
 for(let u=start;u<=H;u+=p){counts[0]++;
 let k=1;for(;k<masks.length;k++){let {p,m}=masks[k];if(!m[offsets[k]+norm(u,p)])break;counts[k]++}
 if(k===masks.length&&gcd(u,v)===1)surv.push([u,v]);
 }}
}
console.log(JSON.stringify({H,ps,counts,surv}));
for(let p of [191,193])console.log(JSON.stringify([p,allowed(...lag(3102%p,2479%p,p),p)]));
