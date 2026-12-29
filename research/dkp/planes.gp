default(nbthreads,1);
must(ok,what)={if(!ok,error(what))};
P=[y^2*z^2-4*y^2*z-3*y^2-2*y*z^2-2*y-3*z^2-4*z+1,y^2*z-y^2+2*y*z^2+2*y-z-1,y^2*z^2+3*y^2-z^2+2*z-1];
r=[-(3*x^2+4*x-1)/(3*x^2+8*x+3),x*(2*x+1)/((x+1)*(x+2)),-(2*x+1)/(x^2+x+1)];
t=[2*x/((x+1)*(3*x+1)),-(x^2-2*x-2)/(x*(x+2)),(x^2+4*x+1)/(x^2-1)];
tag(a,c)={
my(s=(-1+a^2+c+a^2*c)/(-1-a^2-c+a^2*c),p=(c^2-1)/(2*c),q=(s^2-1)/(2*s),w=(a^2-1)/(2*a));
my(e=(-1-a+s-a*s-c-a*c-s*c+a*s*c)*(1+a-s+a*s-c-a*c-s*c+a*s*c)*(1-a-s-a*s+c-a*c+s*c+a*s*c)*(-1+a+s+a*s+c-a*c+s*c+a*s*c)/(8*(a^2-1)*a*(s^2-1)*s*(c^2-1)*c));
return([p*q*w,p/(q*w),q/(p*w),w/(p*q),e]);
};
plane(q,u)={my(W=substvec(q,[y,z],u)*denominator(u[1])^2*denominator(u[2])^2);return(W/pollead(pollead(W)))};
closure(L)=Set(concat([L,apply(t->[-t[1],t[2]],L),apply(t->[1/t[1],1/t[2]],L),apply(t->[-t[1],(t[2]-1)/(t[2]+1)],L)]));
run()={
my(M=tag(y,z),L=[[y,z]],classes=[],A,B,V,disc,except);
must(tag(-y,z)==-M&&tag(1/y,1/z)==-M&&tag(-y,(z-1)/(z+1))==-vecextract(M,[4,3,2,1,5]),"tuple symmetries");
for(j=1,4,L=closure(L));
must(#L==16&&closure(L)==L,"symmetry group");
for(i=1,3,
A=numerator(r[i])-denominator(r[i])*y;B=numerator(t[i])-denominator(t[i])*z;
V=polcoef(B,2,x)*A-polcoef(A,2,x)*B;
must(polresultant(A,B,x)==[-12,-6,3][i]*P[i],"parametric image");
must(substvec(P[i],[y,z],[r[i],t[i]])==0,"lies on plane locus");
must(poldegree(gcd(numerator(r[i]),denominator(r[i])))==0&&poldegree(gcd(numerator(t[i]),denominator(t[i])))==0,"coprimality");
must(V==[6*(2*y*z+y+1)*x+6*z*(y-1),(y*z+5*y+3*z-5)*x+2*(y*z+2*y-2),(y*z+3*y+2*z-2)*x+(2*y*z+z-1)][i],"linear inverse");
except=[-(y+1)/(2*y),5*(1-y)/(y+3),(2-3*y)/(y+2)][i];
must(subst(polcoef(V,1,x),z,except)==0&&subst(P[i],z,except)==[-3*(y-1)^2*(y+1)^2/(4*y^2),-6*(y-2)^2*(y-1)^2/(y+3)^2,12*y^4/(y+2)^2][i],"exceptional cases");
disc=Set(apply(u->plane(P[i],u),L));must(#disc==8&&prod(j=1,#disc,polisirreducible(disc[j])),"image degree");
classes=setunion(classes,disc);
print("family ",i," 8 loci, linear inverse ",V));
must(#classes==24,"distinct loci");
print("PASS planes");
};
run()
