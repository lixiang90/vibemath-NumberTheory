"use strict";
function primes(N){
 const a=new Uint8Array(N+1), out=[];
 for(let x=2;x<=N;x++)if(!a[x]){
  out.push(x);for(let y=x*x;y<=N;y+=x)a[y]=1;
 } return out;
}
function powMod(p,d,q){
 let x=1;
 for(let k=0;k<d;k++)x=x*p%q;
 return x;
}
function cycloMod(p,l,q){
 let v=0,t=1;
 for(let k=0;k<l;k++){v=(v+t)%q;t=t*p%q;}
 return v;
}
function normDelta(l){
 let a=Array(l).fill(0n);a[0]=1n;
 for(let j=1;j<l;j++){
   const b=Array(l).fill(0n);
   for(let k=0;k<l;k++){
     b[(k+l-j)%l]+=a[k];
     b[(k+j)%l]-=a[k];
   }
   a=b;
 }
 const constant=a[0]-a[l-1];
 if(a.slice(1,l-1).some(v=>v!==a[l-1]))throw Error("nonconstant norm");
 return constant;
}
const P=primes(500), Q=primes(10000);
const counts={};
for(const l of [3,5,7,11]){
 if(normDelta(l)!==BigInt(l))throw Error("wrong norm");
 let hit=0,ramified=0;
 for(const p of P)for(const q of Q)if(cycloMod(p,l,q)===0){
   if(q===l){if(p%q!==1)throw Error("ramification");ramified++;continue;}
   if(q===p||p%q===1||powMod(p,l,q)!==1||q%l!==1)throw Error("wrong order");
   const chosen=new Set();
   for(let j=1;j<l;j++)chosen.add(powMod(p,j,q));
   if(chosen.size!==l-1||!chosen.has(p%q)||chosen.has(1))throw Error("wrong splitting");
   for(const z of chosen)if(cycloMod(z,l,q)!==0)throw Error("root");
   hit++;
 }
 counts[l]={hit,ramified};
}
console.log({comparisons:4*P.length*Q.length,counts});
