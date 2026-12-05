// Exact extension of single-x-euler-cutoff.mjs from 10^6 to 10^7.
// Run: node OPN/exponent-sieve/single-x-euler-ten-million.mjs
'use strict';
const LO=1_000_000, HI=10_000_000, SMALL=100_000;
const MR_BOUND=3317044064679887385961981n;
const BASES=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n];
const sieve=new Uint8Array(HI+1), P=[];
for(let i=2;i<=HI;i++)if(!sieve[i]){
  if(i<=SMALL)P.push(i);if(i*i<=HI)for(let j=i*i;j<=HI;j+=i)sieve[j]=1;
}
const PB=P.map(BigInt);
function gcd(a,b){while(b){let c=a%b;a=b;b=c;}return a<0n?-a:a;}
function pow(a,e,m){let z=1n;for(;e;e>>=1n,a=a*a%m)if(e&1n)z=z*a%m;return z;}
function powN(a,e,m){let z=1;for(;e;e=Math.floor(e/2),a=a*a%m)if(e%2)z=z*a%m;return z;}
function probable(n){
  if(n<2n)return false;
  for(const p of BASES)if(n%p===0n)return n===p;
  let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}
  for(const a of BASES){
    let z=pow(a,d,n);if(z===1n||z===n-1n)continue;
    for(let j=1;j<s&&z!==n-1n;j++)z=z*z%n;
    if(z!==n-1n)return false;
  }
  return true;
}
function split(n){
  // Bounded Brent rho. A failed search is an error, not an exclusion.
  for(let c=1n;c<=32n;c++){
    const f=x=>(x*x+c)%n;
    let y=2n,g=1n,a=1,x=0n,t=0n;
    while(g===1n&&a<=(1<<22)){
      x=y;for(let i=0;i<a;i++)y=f(y);
      for(let k=0;k<a&&g===1n;k+=128){
        t=y;let q=1n;
        for(let i=0;i<Math.min(128,a-k);i++){y=f(y);q=q*(x-y)%n;}
        g=gcd(q,n);
      }
      a*=2;
    }
    if(g===n){
      for(let i=0;i<128;i++){t=f(t);g=gcd(x-t,n);if(g!==1n)break;}
    }
    if(g>1n&&g<n&&n%g===0n)return g;
  }
  throw Error('rho failed: '+n);
}

const proven=new Set(), certs=new Map();
function factors(N,hint){
  let z=N;const F=[];
  for(const a of PB){if(a*a>z)break;while(z%a===0n){F.push(a);z/=a;}}
  function visit(n){
    if(n===1n)return;
    if(prime(n,n===N?hint:undefined)){F.push(n);return;}
    const d=split(n);visit(d);visit(n/d);
  }
  visit(z);
  if(F.reduce((a,b)=>a*b,1n)!==N||F.some(a=>!prime(a)))throw Error('factor check');
  return F;
}
function prime(n,hint){
  if(n<=BigInt(HI))return n>=2n&&!sieve[Number(n)];
  if(proven.has(n))return true;
  if(!probable(n))return false;
  if(n>=MR_BOUND){
    const m=n-1n,F=[];
    if(hint){
      const [r,s]=hint;
      if(s===-1)F.push(2n);
      F.push(r,...factors(r+BigInt(s)));
    }else F.push(...factors(m));
    const product=F.reduce((a,b)=>a*b,1n);
    if(m%product!==0n||product*product<=n||F.some(q=>q>=n||!prime(q)))throw Error('Pocklington factor check '+n);
    const A=[];
    for(const q of new Set(F)){
      let found=false;
      for(let a=2n;a<=512n;a++){
        if(pow(a,m,n)!==1n)return false;
        if(gcd(pow(a,m/q,n)-1n,n)===1n){A.push([q,a]);found=true;break;}
      }
      if(!found)throw Error('Pocklington witness search '+n);
    }
    certs.set(n,{F,A});
  }
  proven.add(n);return true;
}
function bad(p,r){const x=p%r;return p%3n!==2n||(x*x+x+1n)%r!==0n;}
function phi(r,s){const t=BigInt(s);return (((r+t)*r+1n)*r+t)*r+1n;}
function phi2(r,s){return r**4n+BigInt(s)*(r**3n+r)+r*r+1n;}
function verifyWitness(r,[p,s]){
  if(p===r||!prime(p)||p%5n!==1n)throw Error('wrong prime');
  if(s===0){if((r+1n)%p!==0n)throw Error('linear witness');}
  else if(phi2(r,s)%p!==0n||!bad(p,r))throw Error('quartic witness');
}
const pos=new Int32Array(HI+1), rows=[], counts={X:0,direct:0,complement:0,exact:0}; let base=0;
for(let r=2;r<=HI;r++)if(!sieve[r]&&(r%60===13||r%60===37)){
  if(r<=LO){base++;continue;}
  let z=(r+1)/2, cand=[];
  for(const p of P){if(p*p>z)break;if(z%p===0){cand.push(p);while(z%p===0)z/=p;}}
  if(z>1)cand.push(z);
  const x=cand.find(p=>p%15===7||p%15===13);
  if(x!==undefined){
    if(x===r||(r+1)%x||sieve[x])throw Error('X certificate');
    counts.X++;continue;
  }
  pos[r]=rows.length+1;
  rows.push({r,w:cand.filter(p=>p%5===1).map(p=>[BigInt(p),0])});
}
for(const p of P)if(p%5===1){
  let A=1,a=2;
  while(A===1){if(a===p)throw Error('order-five root');A=powN(a++,(p-1)/5,p);}
  let z=A;
  for(let j=1;j<=4;j++,z=z*A%p)for(const s of [1,-1]){
    const root=s===1?z:p-z;
    for(let r=LO+1+((root-(LO+1)%p+p)%p);r<=HI;r+=p){
      const k=pos[r];if(k===0)continue;
      const row=rows[k-1];if(row.w.length>=2)continue;
      if(p%3===2&&(p*p+p+1)%r===0)continue;
      const Q=BigInt(p);if(!row.w.some(([q])=>q===Q))row.w.push([Q,s]);
    }
  }
}
const unresolved=[];
for(const {r:i,w} of rows){
  const r=BigInt(i);
  if(w.length>=2){w.slice(0,2).forEach(x=>verifyWitness(r,x));counts.direct++;continue;}
  let valid=false;
  for(const [p,s] of w)if(s!==0){
    const f=phi(r,s);let a=1n,c=f;while(c%p===0n){c/=p;a*=p;}
    if(pow(a,3n,r)!==1n){
      if(a<2n||a*c!==phi2(r,s)||gcd(a,c)!==1n||pow(c,3n,r)===1n||!prime(p))throw Error('complement witness');
      valid=true;break;
    }
  }
  if(valid){counts.complement++;continue;}
  const F=new Map(w);
  for(const s of [1,-1]){
    if(F.size>=2)break;
    for(const q of factors(phi(r,s),[r,s]))if(bad(q,r))F.set(q,s);
  }
  if(F.size<2){unresolved.push(i);continue;}
  [...F].slice(0,2).forEach(x=>verifyWitness(r,x));counts.exact++;
}
// Recheck every recorded large-prime proof, without the probable-prime filter.
for(const [n,{F,A}] of certs){
  const m=n-1n,T=F.reduce((a,b)=>a*b,1n);
  if(T*T<=n||m%T!==0n||F.some(q=>q>=n||!prime(q))||A.length!==new Set(F).size)throw Error('large-prime certificate');
  for(const [q,a] of A)if(!F.includes(q)||pow(a,m,n)!==1n||gcd(pow(a,m/q,n)-1n,n)!==1n)throw Error('large-prime witness');
}
const report={cutoff:HI,base,counts,largePrimeCertificates:certs.size,unresolved};
console.log(JSON.stringify(report,null,2));
if(base!==9832||unresolved.length||Object.values(counts).join()!=='40665,30716,1455,446')throw Error('coverage');