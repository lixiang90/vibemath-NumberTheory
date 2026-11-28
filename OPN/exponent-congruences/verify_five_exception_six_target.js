"use strict";
// Standalone exact numerical certificate, standard Node.js only.
// Use after verify_five_exception_fixed_core.js and verify_five_exception_five_target.js.
function explicitScreen(){
// Node.js. Enumerate explicit six-target sets for the branch with 3 absent.
{
const X=1e6,P=500;
const is=new Uint8Array(X+1).fill(1,2),rem=new Float64Array(X+1),fs=new Map(),ps=[];
for(let p=2;p*p<=X;p++)if(is[p])for(let j=p*p;j<=X;j+=p)is[j]=0;
for(let p=5;p<=X;p++)if(is[p]){ps.push(p);rem[p]=p*p+p+1;fs.set(p,[]);}
function pow(a,e,p){let b=1;while(e){if(e%2)b=b*a%p;a=a*a%p;e=Math.floor(e/2);}return b;}
for(const p of [3,...ps]){let a=[];if(p===3)a=[1];else if(p%3===1){for(let k=2;k<p;k++){let z=pow(k,(p-1)/3,p);if(z!==1){a=[z,p-1-z];break;}}}for(const z of a)for(let j=z;j<=X;j+=p)if(rem[j]){fs.get(j).push(p);while(rem[j]%p===0)rem[j]/=p;}}
const caps=new Map();
for(const p of ps){let f=fs.get(p);if(rem[p]>1)f.push(rem[p]);let l=p%3===1?p:f.at(-1);if(p>P)(caps.get(l)??caps.set(l,[]).get(l)).push(p);}

const F=(a,b=1)=>[BigInt(a),BigInt(b)], mul=(a,b)=>[a[0]*b[0],a[1]*b[1]], add=(a,b)=>[a[0]*b[1]+a[1]*b[0],a[1]*b[1]], cmp=(a,b)=>a[0]*b[1]-a[1]*b[0], prod=as=>as.reduce(mul,F(1)), hp=p=>F(p,p-1);
function req(v,msg){if(!v)throw Error(msg);}
function froot(p){let l=1000,h=p*1000;while(h-l>1){let k=Math.floor((l+h)/2);if(BigInt(k)**6n<=BigInt(p)*10n**18n)l=k;else h=k;}return F(l,l-1000);}

const weightBound=F(1006,1000), W=new Map([...caps].map(([l,a])=>[l,prod(a.map(hp))]));
for(const weight of W.values())req(cmp(weight,weightBound)<0,"tail group below 1.006");
const small=ps.filter(p=>p<=P), other=small.filter(p=>p%3===2&&p!==5&&p!==11);
const cand=[...new Set([...small.filter(p=>p%3===1),...small.filter(p=>p%3===2).flatMap(p=>fs.get(p))])].sort((a,b)=>a-b);

const specs=[
 ["5 exceptional, 11 regular, 31 absent",[7,13,19],1,[31]],
 ["5 exceptional, 11 regular, 31 present",[7,13,19,31],1,[]],
 ["5 regular, 11 exceptional, 19 absent",[7,13,31],1,[19]],
 ["5 regular, 11 exceptional, 19 present",[7,13,31,19],1,[]],
 ["both regular, 13 absent",[7,19,31],0,[13]],
 ["both regular, 13 present",[7,19,31,13],0,[]]];
const candSet=new Set(cand);
const stats=[];
const topWeights=[...W.entries()].sort((a,b)=>{let d=cmp(b[1],a[1]);return d>0n?1:d<0n?-1:0;}).slice(0,12);
for(const [name,fixedT,e,banned] of specs.slice(5)){
 const setup=cand.filter(p=>!fixedT.includes(p)&&!banned.includes(p));const free=6-e-fixedT.length;
 const anonymous=ps.filter(p=>p%3===1&&!candSet.has(p)&&!banned.includes(p)).slice(0,6);
 let n=0,surv=0,best=F(0),worst,remain=[];
 function rec(i,t){
  const T=[...fixedT,...t], S=new Set(T), L=new Set([7,19,31,...T]);
  const reg=other.filter(p=>fs.get(p).every(r=>S.has(r))), opt=other.filter(p=>!reg.includes(p));
  const active=[5,7,11,...reg,...T.filter(p=>p!==7&&p<=P)];
  for(let u=0;u<=free-t.length;u++){
   if(T.length+u<5||(!T.some(p=>p%12===1)&&!u))continue;
   const used=opt.slice(0,free-t.length-u);
   const ub=prod([...active.map(hp),...used.map(hp),...[...L].map(r=>W.get(r)??F(1)),...topWeights.filter(([r])=>!L.has(r)).slice(0,6-L.size).map(([,w])=>w)]);
   const d=add(F(6,X),mul(F(X+2,X*10000),prod([...T,...anonymous.slice(0,u)].map(froot))));
   const threshold=add(ub,mul(F(2),d));
   n++;if(cmp(threshold,F(2))>=0){surv++;remain.push([T,u]);}
   if(cmp(threshold,best)>0){best=threshold;worst=[T,u,active,used,Number(ub[0])/Number(ub[1]),Number(d[0])/Number(d[1])];}
  }
  if(t.length<free)for(let j=i;j<setup.length;j++)rec(j+1,[...t,setup[j]]);
 }
 rec(0,[]);
 stats.push({name,n,surv,threshold:Number(best[0])/Number(best[1]),worst,remain});
} 




const explicit=stats[0].remain.filter(([T,u])=>T.length===6&&!u);
const passed=[];
for(const [T] of explicit){
 const S=new Set(T),reg=ps.filter(p=>p%3===2&&fs.get(p).every(x=>S.has(x)));
 const U=prod([...T,...reg].map(hp)), D=mul(F(X+2,X*10000),prod(T.map(froot)));
 if(cmp(add(U,mul(F(2),D)),F(2))>=0)passed.push(T);
}
if(explicit.length!==369||passed.length!==365)throw Error('unexpected counts');
return passed;
}
}
function smallScreen(){
// Node.js. Enumerate sixth targets in the 67 and 307 families.
{
const X=1e6,P=500;
const is=new Uint8Array(X+1).fill(1,2),rem=new Float64Array(X+1),fs=new Map(),ps=[];
for(let p=2;p*p<=X;p++)if(is[p])for(let j=p*p;j<=X;j+=p)is[j]=0;
for(let p=5;p<=X;p++)if(is[p]){ps.push(p);rem[p]=p*p+p+1;fs.set(p,[]);}
function pow(a,e,p){let b=1;while(e){if(e%2)b=b*a%p;a=a*a%p;e=Math.floor(e/2);}return b;}
for(const p of [3,...ps]){let a=[];if(p===3)a=[1];else if(p%3===1){for(let k=2;k<p;k++){let z=pow(k,(p-1)/3,p);if(z!==1){a=[z,p-1-z];break;}}}for(const z of a)for(let j=z;j<=X;j+=p)if(rem[j]){fs.get(j).push(p);while(rem[j]%p===0)rem[j]/=p;}}
const caps=new Map();
for(const p of ps){let f=fs.get(p);if(rem[p]>1)f.push(rem[p]);let l=p%3===1?p:f.at(-1);if(p>P)(caps.get(l)??caps.set(l,[]).get(l)).push(p);}

const F=(a,b=1)=>[BigInt(a),BigInt(b)], mul=(a,b)=>[a[0]*b[0],a[1]*b[1]], add=(a,b)=>[a[0]*b[1]+a[1]*b[0],a[1]*b[1]], cmp=(a,b)=>a[0]*b[1]-a[1]*b[0], prod=as=>as.reduce(mul,F(1)), hp=p=>F(p,p-1);
function req(v,msg){if(!v)throw Error(msg);}
function froot(p){let l=1000,h=p*1000;while(h-l>1){let k=Math.floor((l+h)/2);if(BigInt(k)**6n<=BigInt(p)*10n**18n)l=k;else h=k;}return F(l,l-1000);}

const weightBound=F(1006,1000), W=new Map([...caps].map(([l,a])=>[l,prod(a.map(hp))]));
for(const weight of W.values())req(cmp(weight,weightBound)<0,"tail group below 1.006");
const small=ps.filter(p=>p<=P), other=small.filter(p=>p%3===2&&p!==5&&p!==11);
const cand=[...new Set([...small.filter(p=>p%3===1),...small.filter(p=>p%3===2).flatMap(p=>fs.get(p))])].sort((a,b)=>a-b);

const specs=[
 ["5 exceptional, 11 regular, 31 absent",[7,13,19],1,[31]],
 ["5 exceptional, 11 regular, 31 present",[7,13,19,31],1,[]],
 ["5 regular, 11 exceptional, 19 absent",[7,13,31],1,[19]],
 ["5 regular, 11 exceptional, 19 present",[7,13,31,19],1,[]],
 ["both regular, 13 absent",[7,19,31],0,[13]],
 ["both regular, 13 present",[7,19,31,13],0,[]]];
const candSet=new Set(cand);
const stats=[];
const topWeights=[...W.entries()].sort((a,b)=>{let d=cmp(b[1],a[1]);return d>0n?1:d<0n?-1:0;}).slice(0,12);
for(const [name,fixedT,e,banned] of specs.slice(5)){
 const setup=cand.filter(p=>!fixedT.includes(p)&&!banned.includes(p));const free=6-e-fixedT.length;
 const anonymous=ps.filter(p=>p%3===1&&!candSet.has(p)&&!banned.includes(p)).slice(0,6);
 let n=0,surv=0,best=F(0),worst,remain=[];
 function rec(i,t){
  const T=[...fixedT,...t], S=new Set(T), L=new Set([7,19,31,...T]);
  const reg=other.filter(p=>fs.get(p).every(r=>S.has(r))), opt=other.filter(p=>!reg.includes(p));
  const active=[5,7,11,...reg,...T.filter(p=>p!==7&&p<=P)];
  for(let u=0;u<=free-t.length;u++){
   if(T.length+u<5||(!T.some(p=>p%12===1)&&!u))continue;
   const used=opt.slice(0,free-t.length-u);
   const ub=prod([...active.map(hp),...used.map(hp),...[...L].map(r=>W.get(r)??F(1)),...topWeights.filter(([r])=>!L.has(r)).slice(0,6-L.size).map(([,w])=>w)]);
   const d=add(F(6,X),mul(F(X+2,X*10000),prod([...T,...anonymous.slice(0,u)].map(froot))));
   const threshold=add(ub,mul(F(2),d));
   n++;if(cmp(threshold,F(2))>=0){surv++;remain.push([T,u]);}
   if(cmp(threshold,best)>0){best=threshold;worst=[T,u,active,used,Number(ub[0])/Number(ub[1]),Number(d[0])/Number(d[1])];}
  }
  if(t.length<free)for(let j=i;j<setup.length;j++)rec(j+1,[...t,setup[j]]);
 }
 rec(0,[]);
 stats.push({name,n,surv,threshold:Number(best[0])/Number(best[1]),worst,remain});
} 



function buildTail(extra, cap){

const X=10n**6n,Y2=10n**18n, M=10n**15n, S=[7n,13n,19n,31n,BigInt(extra)];
const F=(a,b=1n)=>[BigInt(a),BigInt(b)],mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],add=(a,b)=>[a[0]*b[1]+a[1]*b[0],a[1]*b[1]],cmp=(a,b)=>a[0]*b[1]-a[1]*b[0],prod=as=>as.reduce(mul,F(1));
function isqrt(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2)),b=(a+n/a)>>1n;while(b<a){a=b;b=(a+n/a)>>1n;}return a;}
function sixth(n){let a=1000n,b=1000n*n;while(b-a>1n){let c=(a+b)>>1n;if(c**6n<=n*10n**18n)a=c;else b=c;}return a;}
const baseProd=prod(S.map(p=>{let z=sixth(p);return F(z,z-1000n);}));
const H=F(...cap);
function tail(q){
 let sum=0n,n=0;
 function walk(i,m){if(i===S.length){let d=isqrt(m);if(d<X)d=X;sum+=M/d+1n;n++;return;}
 for(let w=m;w<=Y2;w*=S[i])walk(i+1,w);}
 for(let w=q;w<=Y2;w*=q)walk(0,w);
 const d=mul(F(X+2n,X),add(F(sum,M),mul(F(1,1000000),mul(baseProd,F(1000n,sixth(q)-1000n)))));
 return [add(d,F(140,10n**8n)),n];
}
function pass(q){let [d]=tail(q);return cmp(add(mul(H,F(q,q-1n)),mul(F(2),d)),F(2))<0;}

return {tail,pass};}

const out=[];
for(const [extra,cap,cut] of [[67,[9715040803n,4867153920n],1418],[307,[3021371507n,1516320000n],523]]){
 const T=[7,13,19,31,extra], S=new Set(T), C=new Set(cand),groups=new Map();
 for(const p of ps)if(p%3===2){
  const diff=fs.get(p).filter(r=>!S.has(r));
  if(diff.length===1&&!C.has(diff[0]))(groups.get(diff[0])??groups.set(diff[0],[]).get(diff[0])).push(p);
 }
 const tt=buildTail(extra,cap), [d0]=tt.tail(523n), H=F(...cap), candidates=[...new Set([...ps.filter(p=>p<cut&&p%3===1&&!C.has(p)),...groups.keys()])].sort((a,b)=>a-b);
 if(!tt.pass(BigInt(cut)))throw Error("bad empty cutoff");
 const keep=[];
 for(const q of candidates){
  const p=groups.get(q)??[];
  const U=mul(mul(H,hp(q)),prod(p.map(hp)));
  if(cmp(add(U,mul(F(2),d0)),F(2))<0n)continue;
  const [d]=tt.tail(BigInt(q));
  if(cmp(add(U,mul(F(2),d)),F(2))>=0n)keep.push([q,p]);
 }
 out.push({extra,total:candidates.length,keep});
}
if(out.map(x=>x.total+','+x.keep.length).join(';')!=='11539,66;11155,1')throw Error('unexpected counts');
return out;
}
}
function coreCaps(){
// Run with Node.js. Bounds the missing prime in the three six-target empty groups.
function check(ok,message){if(!ok)throw Error(message);}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
check(2801===1+7+7**2+7**3+7**4&&prime(2801)&&2801%3===2,"forced regular base");
check(2801**2+2801+1===37*43*4933&&[37,43,4933].every(prime),"three missing targets");
function coreMaxima(){
const X=10n**16n, max=X*X+X+1n;
const G=([a,b])=>{let x=a,y=b;while(y)[x,y]=[y,x%y];return [a/x,b/x];};
const F=(a,b=1n)=>[BigInt(a),BigInt(b)], mul=(a,b)=>G([a[0]*b[0],a[1]*b[1]]), cmp=(a,b)=>a[0]*b[1]-a[1]*b[0];
function isqrt(n){if(n<2n)return n;let g=1n<<BigInt(Math.ceil(n.toString(2).length/2));let h=(g+n/g)>>1n;while(h<g){g=h;h=(g+n/g)>>1n;}return g;}
const ok=Array.from({length:576},(_,i)=>i).reduce((s,i)=>(s.add(i*i%576),s),new Set());
function smooth(T){
 let ans=[];
 function go(i,v){
  if(i===T.length){let d=4n*v-3n;if(!ok.has(Number(d%576n)))return;let r=isqrt(d),q=(r-1n)/2n;if(r*r===d&&q%6n===5n&&q<=X)ans.push(q);return;}
  for(let w=v;w<=max;w*=BigInt(T[i]))go(i+1,w);
 }
 go(0,1n);return ans;
}
function ints(p,role,optional){
 p=BigInt(p);const v=optional?[[F(1),F(1),0,false]]:[];
 for(let e=p===7n?22:role==="Euler"?1:2;;e+=role==="Euler"?4:2){
  if(((e+1)%3===0)!==(role==="reg"))continue;
  let pow=p**BigInt(e),val=F(p*pow-1n,(p-1n)*pow);
  if((p-1n)*pow>10n**10n){v.push([val,F(p,p-1n),e,true]);break;}
  v.push([val,val,e,false]);
 }
 return v;
}
if(8n**4n>=7n*5n**4n||(X+2n)*8n**5n>=140n*X*3n**5n)throw Error("fine tail bound");


const out=[];
for(const extra of [67,79,307]){
 const T=[7,13,19,31,extra],R=smooth(T).map(Number).sort((a,b)=>a-b);
 for(const pi of [...T.filter(p=>p%12===1),0]){
 const rows=[...T.map(p=>[p,ints(p,p===pi?"Euler":"ex",false).filter(x=>p!==7||x[2]!==4)]),...R.map(p=>[p,ints(p,"reg",p!==5&&p!==11)])].sort((a,b)=>a[0]-b[0]);
 const n=rows.length,su=Array(n+1);su[n]=F(1);
 for(let i=n-1;i>=0;i--)su[i]=mul(su[i+1],rows[i][1].at(-1)[1]);
 let best=F(0),cross=false;
 function go(i,l,h,es){
  if(cross||cmp(l,F(2))>0||cmp(mul(h,su[i]),F(199,100))<0)return;
  if(i===n){let mp=new Map(rows.map(([p],j)=>[p,es[j]]));if(mp.get(13)===1&&(mp.get(191)||mp.get(653)))return;
  if(cmp(h,best)>0)best=h;if(cmp(h,F(2))>=0)cross=true;return;}
  for(const [l2,h2,e] of rows[i][1])go(i+1,mul(l,l2),mul(h,h2),[...es,e]);
 }
 go(0,F(1),F(1),[]);out.push([extra,R,pi,cross,Number(best[0])/Number(best[1]),best.map(String)]);
 }
}
return out;
}
const rows=coreMaxima();
const caps=[[67,9715040803n,4867153920n],[79,7465495851947n,3733004880000n],[307,3021371507n,1516320000n]];
for(const [extra,n,d] of caps){
 const r=rows.filter(x=>x[0]===extra);
 check(r.length===2&&r.every(x=>!x[3]&&BigInt(x[5][0])*d<=BigInt(x[5][1])*n),'core bound');
 check(r.some(x=>BigInt(x[5][0])*d===BigInt(x[5][1])*n),'core bound witness');
}
return rows;

}
function wideScreen(){
// Node.js. Enumerate the sixth target in the unlocated 79 family.
const candidates=[];
for(let p=5;p<=500;p+=2){
 let prime=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){prime=false;break;}
 if(!prime)continue;
 if(p%3===1){candidates.push(p);continue;}
 let n=p*p+p+1;
 for(let d=2;d*d<=n;d++)if(n%d===0){candidates.push(d);while(n%d===0)n/=d;}
 if(n>1)candidates.push(n);
}
if(new Set(candidates).size!==77)throw Error("explicit candidate count");
function buildTail(extra, cap){

const X=50000000n,Y2=10n**18n, M=10n**15n, S=[7n,13n,19n,31n,BigInt(extra)];
const F=(a,b=1n)=>[BigInt(a),BigInt(b)],mul=(a,b)=>[a[0]*b[0],a[1]*b[1]],add=(a,b)=>[a[0]*b[1]+a[1]*b[0],a[1]*b[1]],cmp=(a,b)=>a[0]*b[1]-a[1]*b[0],prod=as=>as.reduce(mul,F(1));
function isqrt(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2)),b=(a+n/a)>>1n;while(b<a){a=b;b=(a+n/a)>>1n;}return a;}
function sixth(n){let a=1000n,b=1000n*n;while(b-a>1n){let c=(a+b)>>1n;if(c**6n<=n*10n**18n)a=c;else b=c;}return a;}
const baseProd=prod(S.map(p=>{let z=sixth(p);return F(z,z-1000n);}));
const H=F(...cap);
function tail(q){
 let sum=0n,n=0;
 function walk(i,m){if(i===S.length){let d=isqrt(m);if(d<X)d=X;sum+=M/d+1n;n++;return;}
 for(let w=m;w<=Y2;w*=S[i])walk(i+1,w);}
 for(let w=q;w<=Y2;w*=q)walk(0,w);
 const d=mul(F(X+2n,X),add(F(sum,M),mul(F(1,1000000),mul(baseProd,F(1000n,sixth(q)-1000n)))));
 return [add(d,F(140,10n**8n)),n];
}
function pass(q){let [d]=tail(q);return cmp(add(mul(H,F(q,q-1n)),mul(F(2),d)),F(2))<0;}

return {tail,pass};}

const M=10n**15n, X=50000000, cutoff=92219, cap=[7465495851947n,3733004880000n], tt=buildTail(79,cap);
const C=new Set(candidates), marked=new Uint8Array(X+1);
for(let p=2;p*p<=X;p++)if(!marked[p])for(let n=p*p;n<=X;n+=p)marked[n]=1;
const weights=new Map();
function collect(q,w){if(!C.has(q)){const total=(weights.get(q)??0)+w;if(!Number.isSafeInteger(total))throw Error("weight is not exact");weights.set(q,total);}}
function power(r,e){let v=1;for(let j=0;j<e;j++)v*=r;return v;}
for(let p=5;p<=X;p+=6){
 if(marked[p])continue;
 let m=p*p+p+1;
 for(const t of [7,13,19,31,79])while(m%t===0)m/=t;
 if(m<523)continue;
 const w=Math.floor(1e15/(p-1))+2;
 if(w*(p-1)<1e15)throw Error("wrong rounding direction");
 collect(m,w);
 for(let e=2;e<=5&&power(523,e)<=m;e++){
  let r=Math.floor(m**(1/e));
  while(power(r+1,e)<=m)r++;
  while(power(r,e)>m)r--;
  if(r>=523&&power(r,e)===m)collect(r,w);
 }
}
function minWeight(q){
 const [d]=tt.tail(BigInt(q)),N=BigInt(q), den=cap[1]*(N-1n);
 const a=(2n*den-cap[0]*N)*d[1]-2n*d[0]*den, b=2n*d[1]*den;
 if(a<=0n)return 0;
 return Number((M*a+b-1n)/b);
}
if(!tt.pass(BigInt(cutoff)))throw Error("invalid cutoff");
const bins=[];
for(let q=cutoff;q<=X*X+X+1;q=Math.ceil(q*1.15))bins.push([q,minWeight(q)]);
const isPrime=p=>{
 if(p<=X)return !marked[p];
 for(let d=3;d*d<=p;d+=2)if(!marked[d]&&p%d===0)return false;
 return true;
};
const keep=[], allSmall=[];
for(let q=523;q<cutoff;q+=6)if(!marked[q]&&!C.has(q))allSmall.push(q);
let prescreen=0, empty=0;
for(const q of allSmall)if((weights.get(q)??0)>=minWeight(q)){keep.push(q);if(!weights.has(q))empty++;}
for(const [q,w] of weights){
 if(q<cutoff||q%6!==1)continue;
 let l=0,h=bins.length;
 while(h-l>1){const i=(l+h)>>1;if(q<bins[i][0])h=i;else l=i;}
 if(w<bins[l][1])continue;
 prescreen++;
 if(w>=minWeight(q)&&isPrime(q))keep.push(q);
}
keep.sort((a,b)=>a-b);
if(keep.length!==4803||empty!==4294||allSmall.length!==4359)throw Error("unexpected candidate counts");
if(keep.at(-1)!==329404351)throw Error("unexpected largest candidate");
return keep;

}
const F=(a,b=1n)=>[BigInt(a),BigInt(b)], mul=(a,b)=>[a[0]*b[0],a[1]*b[1]], cmp=(a,b)=>a[0]*b[1]-a[1]*b[0];
function isqrt(n){if(n<2n)return n;let g=1n<<BigInt(Math.ceil(n.toString(2).length/2));let h=(g+n/g)>>1n;while(h<g){g=h;h=(g+n/g)>>1n;}return g;}


function preimageFinder(Y,initial){
const X=Y,max=X*X+X+1n;
const wheel=576*5*7*11, mod=BigInt(wheel), ok=new Uint8Array(wheel);
for(let j=0;j<wheel;j++)ok[j*j%wheel]=1;
const core=initial.map(BigInt), V=[];
function gen(i,m){if(i===core.length){V.push(m);return;}for(let w=m;w<=max;w*=core[i])gen(i+1,w);}
gen(0,1n); V.sort((a,b)=>a<b?-1:a>b?1:0);
const residue=new Uint32Array(V.map(m=>Number(m%mod)));
function index(top){let l=0,h=V.length;while(l<h){let x=(l+h)>>1;if(V[x]<=top)l=x+1;else h=x;}return l;}
function scan(w){
 const a=Number(w%mod);
 const M=index(max/w), ans=[];
 for(let i=0;i<M;i++){
  if(!ok[(4*(a*residue[i]%wheel)+wheel-3)%wheel])continue;
  const d=4n*w*V[i]-3n, u=isqrt(d), p=(u-1n)/2n;
  if(u*u===d&&p%6n===5n&&p<=X)ans.push(p);
 }
 return ans;
}

const common=scan(1n);
return T=>{
 const extra=T.filter(t=>!initial.includes(t)).map(BigInt);
 const ans=[...common];
 function visit(i,m){if(i===extra.length){if(m>1n)ans.push(...scan(m));return;}for(let w=m;w<=max;w*=extra[i])visit(i+1,w);}
 if(extra.length)visit(0,1n);
 return ans.filter(p=>T.every(t=>p%BigInt(t)!==0n));
};
}
function ints(p,role,optional){
 p=BigInt(p);const v=optional?[[F(1),F(1)]]:[];
 for(let e=p===7n?22:role==="Euler"?1:2;;e+=role==="Euler"?4:2){
  if(((e+1)%3===0)!==(role==="reg"))continue;
  let pow=p**BigInt(e),val=F(p*pow-1n,(p-1n)*pow);
  if((p-1n)*pow>10n**10n){v.push([val,F(p,p-1n)]);break;}
  v.push([val,val]);
 }
 return v;
}
const hiThreshold=F(2);

function req(condition,message){if(!condition)throw Error(message);}


function order(p,R){
 const r=BigInt(R), x=p%r; if(!x)throw Error("nonunit");
 const pow=(e)=>{let a=x,b=1n;for(let n=BigInt(e);n;n>>=1n,a=a*a%r)if(n&1n)b=b*a%r;return b};
 let ord=R-1,k=ord;
 for(let d=2;d*d<=k;d++)if(k%d===0){while(k%d===0)k/=d;while(ord%d===0&&pow(ord/d)===1n)ord/=d;}
 if(k>1)while(ord%k===0&&pow(ord/k)===1n)ord/=k;
 return ord;
}

function regular(T,p,optional){
 const es=[...new Set(T.map(r=>order(p,r)).filter(n=>n%6===3))].sort((a,b)=>a-b).map(n=>n-1);
 const choices=optional?[[F(1),F(1)]]:[];
 let cap=0,maxpow=1n;
 while((p-1n)*maxpow<=10n**10n){cap++;maxpow*=p;}
 for(const e of es){
  let power=p**BigInt(Math.min(e,cap)), h=F(p*power-1n,(p-1n)*power);
  if(e>=cap){choices.push([h,F(p,p-1n)]);break;}
  choices.push([h,h]);
 }
 return choices;
}
function prime(p){for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;}
function boxes(T,pi,R,Y){
 const count=6n, fine=360n;
 const root=isqrt(Y);
 req(root*root===Y&&8n**4n<7n*5n**4n&&(Y+2n)*8n**count<fine*Y*3n**count,"fine tail bound");
 const loThreshold=F(2n*(root-fine),root);
 const domains=[
  ...T.map(p=>ints(p,p===pi?"Euler":"ex",false)),
  ...R.map(p=>regular(T,p,p!==5n&&p!==11n))
 ];
 if(domains.some(x=>!x.length))return null;
 const lower=Array(domains.length+1);lower[domains.length]=F(1);
 for(let i=domains.length-1;i>=0;i--)lower[i]=mul(lower[i+1],domains[i][0][0]);
 const suffix=Array(domains.length+1);suffix[domains.length]=F(1);
 for(let i=domains.length-1;i>=0;i--)suffix[i]=mul(suffix[i+1],domains[i].at(-1)[1]);
 let best=F(0),num=0;
 function go(i,lo,hi){if(num)return;
  if(cmp(mul(lo,lower[i]),hiThreshold)>0||cmp(mul(hi,suffix[i]),loThreshold)<0)return;
  if(i===domains.length){num++;if(cmp(hi,best)>0)best=hi;return;}
  for(const [a,b] of domains[i])go(i+1,mul(lo,a),mul(hi,b));
 }
 go(0,F(1),F(1));return num>0;
}




function checkIntervals(rows,Y,core){
 const find=preimageFinder(Y,core),cache=new Map(),out=[];
 for(const [T,pi] of rows){
  const key=T.join(",");
  if(!cache.has(key))cache.set(key,find(T));
  const R=cache.get(key);
  req(R.includes(5n)&&R.includes(11n),"missing mandatory preimages");
  if(boxes(T,pi,R,Y))out.push([T,pi,R.map(String)]);
 }
 return out;
}
const rows=sets=>sets.flatMap(T=>T.filter(t=>t%12===1).map(pi=>[T,pi]));
const core=[7,13,19,31], Y=10n**16n;
coreCaps();
const A=rows(explicitScreen());
const a=checkIntervals(A,Y,core);
req(A.length===635&&a.length===1&&a[0][1]===14401&&a[0][0].slice().sort((x,y)=>x-y).join()==="7,13,19,31,79,14401","unexpected explicit survivors");
req(prime(379)&&379%3===1&&14402%379===0&&!a[0][0].includes(379),"Euler factor witness");
console.log("explicit choices:", A.length, "none survives");
const B=rows(smallScreen().flatMap(({extra,keep})=>keep.map(([q])=>[...core,extra,q])));
const b=checkIntervals(B,Y,core);
req(B.length===102&&b.length===0,"67 and 307 families");
console.log("67/307 choices:", B.length, "none survives");
const C=rows(wideScreen().map(q=>[...core,79,q]));
const c=checkIntervals(C,Y,[...core,79]);
req(C.length===7178&&c.length===118,"79 family, 10^16");
console.log("79 choices:", C.length, "after 10^16:",c.length);
const d=checkIntervals(c,10n**24n,[...core,79]);
req(d.length===0,"79 family, 10^24");
console.log("79 choices after 10^24:",d.length);
