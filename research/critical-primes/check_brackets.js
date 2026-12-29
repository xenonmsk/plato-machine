
let tests=0, unique=0,states=0,prior=0,bracks=0,poly=0,forcing=0;
function ok(x,msg){if(!x)throw Error(msg);tests++}
function bin(n,k){if(k<0||k>n)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n+1-i)/BigInt(i);return a}
function* subset(N,k,s=0,a=[]){if(k===0){yield a.slice();return}for(let j=s;j<=N-k;j++){a.push(j);yield*subset(N,k-1,j+1,a);a.pop()}}
const P=[11,13,17,19,23,29,31],L0=3,m=1,ks=[2,3],qbase=13n;
function price(T){let d=1n;for(let i of T)d*=BigInt(P[i]);let b=0,u=1n;while(u<d){u*=qbase;b++}return b}
function tag(A,h){let I=A.map((v,i)=>v===h?i:-1).filter(i=>i>=0);let E=I.filter(i=>i<L0).slice(0,m).concat(I.filter(i=>i>=L0));return E.length>=ks[h-1]?E.slice(0,ks[h-1]):null}
function validT(A,h,T){if(T.some(i=>A[i]!==h))return false;let lo=T.filter(i=>i<L0),hi=T.filter(i=>i>=L0);if(lo.length>m||hi.length===0)return false;let F=[];for(let i=0;i<L0;i++)if(!lo.includes(i)&&(lo.length<m||i<lo[lo.length-1]))F.push(i);for(let i=L0;i<hi[hi.length-1];i++)if(!hi.includes(i))F.push(i);return F.every(i=>A[i]!==h)}
let W={},den=0n;
for(let h=1;h<=2;h++)W[h]={};
for(let z=0;z<3**P.length;z++){let k=z,A=P.map(()=>{let a=k%3;k=(k-a)/3;return a}),weight=P.reduce((v,p,i)=>v*BigInt(A[i]?1:p-3),1n);den+=weight;states++;
 let tag0=tag(A,1),tag1=tag(A,2),j0=tag0?price(tag0):0,j1=tag1?price(tag1):0, key=j0+","+j1; W[key]=(W[key]||0n)+weight;
 for(let h of [1,2]){let T=tag(A,h),valid=[...subset(P.length,ks[h-1])].filter(S=>validT(A,h,S));ok(valid.length===(T?1:0),"unique cheapest clipped tag");if(T){ok(T.join()==valid[0].join(),"tag equality");unique++}
  for(let i=0;i<P.length;i++)if(A[i]!==h){let B=A.slice();B[i]=h;let U=tag(B,h);if(T)ok(!!U&&price(U)<=price(T),"adding hit cumulative failure monotone")}
 }
 // layer product Bonferroni exact pointwise upper/lower for bucket multiplicities
 let Z=Array(8).fill(0);if(j0)Z[j0]++;if(j1)Z[j1]++;
 let U=Z.map((z,i)=>1n-BigInt(z)+bin(z,2)),G=Z.map(z=>bin(z,2)),upper=U.reduce((a,b)=>a*b,1n),lower=upper-U.reduce((v,u,j)=>v+G[j]*U.filter((_,k)=>k!==j).reduce((a,b)=>a*b,1n),0n),target=BigInt(!j0&&!j1);
 ok(lower<=target&&target<=upper,"layer outer bracket");bracks++;
 // Central selected tag terms J-nohit and exact per-band Bonferroni on arbitrary active states
 let bands=[A.slice(0,3),A.slice(3)];let n=bands.map(a=>a.filter(v=>v!==0).length);U=n.map(z=>1n-BigInt(z)+bin(z,2));G=n.map(z=>bin(z,2));upper=U.reduce((a,b)=>a*b,1n);lower=upper-G.reduce((v,g,j)=>v+g*U.filter((_,k)=>k!==j).reduce((a,b)=>a*b,1n),0n);target=BigInt(n.every(x=>x===0));ok(lower<=target&&target<=upper,"band nohit bracket");bracks++;
}
// exact categorical conditional probability and restoring selected-target columns
function independentWeight(ps,L){let a=Array(2**ps.length).fill(0n);for(let z=0;z<a.length;z++){let w=1n;for(let i=0;i<ps.length;i++)w*=BigInt(z>>i&1?1:ps[i]-1);a[z]=w}return a}
let a=independentWeight(P.map(p=>p-1)),Aprod=a.reduce((x,y)=>x+y,0n);
for(let k=1;k<=5;k++){let fail=a.reduce((v,w,z)=>v+(z.toString(2).replace(/0/g,"").length>=k?w:0n),0n);
 for(let S of [...subset(P.length,1),...subset(P.length,2),...subset(P.length,3)]){let denS=S.reduce((v,i)=>v*BigInt(P[i]-1),1n),s=S.length,need=k-s,r0=a.reduce((v,w,z)=>v+(S.every(i=>(z>>i)&1)&&z.toString(2).replace(/0/g,"").length>=k?w:0n),0n),tail=a.reduce((v,w,z)=>v+(z.toString(2).replace(/0/g,"").length>=need?w:0n),0n);ok(r0*denS<=tail,"forcing tail reduction");forcing++}
}
for(let z=0;z<2**P.length;z++){ // fixed target hit pattern; compare actual other-row cap with columns deleted
 let I=P.map((_,i)=>i).filter(i=>(z>>i)&1),D=P.reduce((v,p)=>v*BigInt(p-2),1n),F=0n,FD=0n,empty=D,delDen=1n;
 for(let i of I){empty=empty/BigInt(P[i]-2)*BigInt(P[i]-3);delDen*=BigInt(P[i]-2)}
 for(let y=0;y<2**P.length;y++){let cnt=y.toString(2).replace(/0/g,"").length,w=1n;for(let i=0;i<P.length;i++)w*=BigInt(y>>i&1?1:P[i]-3);if(cnt<3)F+=w;if(I.every(i=>!(y>>i&1))&&cnt<3)FD+=w}
 // delete columns (force own other root absent) vs unconditional: FD/empty
 ok(FD*D>=F*empty,"decreasing cap deletion cannot hurt");ok(FD<=F,"restoration empty gives probability lower");prior++;
}
// direct bounded-Boolean active-subset finite difference stopping bound
for(let mask=0;mask<2**7;mask++){let I=P.map((_,i)=>i).filter(i=>mask>>i&1),f=S=>BigInt((S.filter(i=>i<3).length>=1&&S.filter(i=>i>=3).length>=2)?1:0);
 let c=T=>{let s=0n;for(let z=0;z<2**T.length;z++){let U=T.filter((_,i)=>z>>i&1);s+=(T.length-U.length)%2?-f(U):f(U)}return s};
 for(let degree=1;degree<=4;degree++){let trunc=0n;for(let a=0;a<degree;a++)for(let J of subset(I.length,a))trunc+=c(J.map(i=>I[i]));let e=(1n+3n**BigInt(degree))*bin(I.length,degree),real=f(I);ok(trunc-e<=real&&real<=trunc+e,"finite difference pointwise");poly++}
}
// directed rational arithmetic for g_{1/2} extrema at b=.5,.9
function gcd(a,b){if(a<0n)a=-a;while(b){let c=a%b;a=b;b=c}return a}
function F(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
function logInterval(x){let y=div(sub(x,F(1)),add(x,F(1)));ok(!lt(y,F(0))&&lt(y,F(1)),"positive log range");let z=y,S=F(0);for(let n=0;n<40;n++){S=add(S,div(z,F(2*n+1)));z=mul(z,mul(y,y))}let R=div(z,mul(F(81),sub(F(1),mul(y,y))));return [mul(F(2),S),mul(F(2),add(S,R))]}
let [l2,u2]=logInterval(F(2)), cert=[];
for(let b of [F(1,2),F(9,10)]){let xlo=div(b,u2),xhi=div(b,l2),[ll]=logInterval(mul(F(2),xlo)),upper=add(sub(sub(b,F(1,2)),mul(xlo,ll)),xhi);ok(lt(upper,F(465,1000)),"Gamma strict");cert.push(Number(upper[0]*1000000000n/upper[1])/1000000000)}
console.log(JSON.stringify({tests,states,unique,prior,bracks,poly,forcing,g_upper:cert,reference_den:den.toString()}));
