// Exact finite certificate for the singleton-X, 5-covered Euler branch.
// Run: node OPN/exponent-sieve/single-x-euler-cutoff.mjs
'use strict';
const LIMIT=1_000_000, SMALL=10_000;
const BASES=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n];
// Sorenson–Webster, Theorem 1.1; strict bound for the first 13 prime bases.
const MR_BOUND=3317044064679887385961981n;
const spf=new Uint32Array(LIMIT+1), primes=[];
for(let n=2;n<=LIMIT;n++)if(spf[n]===0){
  spf[n]=n; primes.push(n);
  if(n*n<=LIMIT)for(let k=n*n;k<=LIMIT;k+=n)if(spf[k]===0)spf[k]=n;
}
function primeDivisorsSmall(n){
  const out=[];while(n>1){const p=spf[n];if(!p)throw Error('SPF range');out.push(BigInt(p));while(n%p===0)n/=p;}
  return out;
}
function pow(a,e,m){let z=1n;for(;e;e>>=1n,a=a*a%m)if(e&1n)z=z*a%m;return z;}
function gcd(a,b){while(b!==0n){const c=a%b;a=b;b=c;}return a<0n?-a:a;}
function prime(n){
  if(n<2n)return false;
  if(n>=MR_BOUND)throw Error('primality range');
  for(const p of BASES)if(n%p===0n)return n===p;
  let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}
  for(const a of BASES){
    let z=pow(a,d,n);if(z===1n||z===n-1n)continue;
    let j=1;while(j<s&&z!==n-1n){z=z*z%n;j++;}
    if(z!==n-1n)return false;
  }
  return true;
}
function split(n){
  // Bounded Brent rho. A failed search is an error, not an exclusion.
  for(let c=1n;c<=32n;c++){
    const f=x=>(x*x+c)%n;
    let y=2n,g=1n,a=1,x=0n,t=0n;
    while(g===1n&&a<=1<<20){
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
const P5=primes.filter(p=>p<=SMALL&&p%5===1), B5=P5.map(BigInt);
function fullFactors(n){
  let z=n;const F=[];
  for(const p of B5){if(p*p>z)break;while(z%p===0n){F.push(p);z/=p;}}
  function visit(a){if(a===1n)return;if(prime(a)){F.push(a);return;}const d=split(a);visit(d);visit(a/d);}
  visit(z);
  if(F.reduce((a,b)=>a*b,1n)!==n||F.some(p=>!prime(p)))throw Error('factor certificate');
  return F;
}
function phi(r,s){return (((r+BigInt(s))*r+1n)*r+BigInt(s))*r+1n;}
function forbidden(q,r){const a=q%r;return q%3n!==2n||(a*a+a+1n)%r!==0n;}
const isX=p=>p%15n===7n||p%15n===13n;
const counts={baseline:[0,0,0],extension:[0,0,0]}, unresolved=[];
let cheap=0;
for(const i of primes){
  if(i%60!==13&&i%60!==37)continue;
  const r=BigInt(i), row=counts[i<=100_000?'baseline':'extension'];
  row[0]++;
  const Rp1=primeDivisorsSmall((i+1)/2), second=Rp1.find(isX);
  if(second!==undefined){
    if(second===r||!prime(second)||(r+1n)%second!==0n)throw Error('X witness');
    row[1]++; cheap++; continue;
  }
  const E=new Map(Rp1.filter(q=>q%5n===1n).map(q=>[q,0]));
  for(const q of P5){
    if(E.size>=2)break;
    const a=i%q, Q=BigInt(q);
    if(E.has(Q)||!forbidden(Q,r))continue;
    for(const s of [1,-1]){
      let z=1;for(const t of [s,1,s,1])z=(z*a+t+q)%q;
      if(z===0){E.set(Q,s);break;}
    }
  }
  if(E.size>=2)cheap++;
  for(const s of [1,-1]){
    if(E.size>=2)break;
    for(const q of fullFactors(phi(r,s)))if(forbidden(q,r))E.set(q,s);
  }
  if(E.size<2){unresolved.push(i);continue;}
  // Verify the selected witnesses independently by direct integer arithmetic.
  for(const [q,s] of [...E].slice(0,2)){
    const source=s===0?r+1n:r**4n+BigInt(s)*r**3n+r*r+BigInt(s)*r+1n;
    if(!prime(q)||q===r||q%5n!==1n||source%q!==0n||
       (s!==0&&q%3n===2n&&(q*q+q+1n)%r===0n))throw Error('exception witness');
  }
  row[2]++;
}
const report={cutoff:LIMIT,counts,cheap,unresolved};
console.log(JSON.stringify(report,null,2));
if(unresolved.length||counts.baseline.join()!=='1205,647,558'||
   counts.extension.join()!=='8627,4739,3888')throw Error('coverage');
