// Run with Node.js. Upper and lower intervals are scaled by 10^12 and rounded outwards.
function evaluateRows(rows){
 const scale=10n**60n;
 const int=n=>[BigInt(n)*scale,BigInt(n)*scale];
 const dec=t=>{const [a,b=""]=t.split("."); const z=BigInt(a||"0")*scale+BigInt(b.padEnd(60,"0"));return [z,z]};
 const floor=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
 const ceil=(a,b)=>-floor(-a,b);
 const add=(x,y)=>[x[0]+y[0],x[1]+y[1]],sub=(x,y)=>[x[0]-y[1],x[1]-y[0]];
 const mul=(x,y)=>{const k=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]].sort((a,b)=>a<b?-1:a>b?1:0);return [floor(k[0],scale),ceil(k[3],scale)]};
 const div=(x,y)=>{if(y[0]<=0)throw Error("denom");return mul(x,[floor(scale*scale,y[1]),ceil(scale*scale,y[0])]);};
 const min=(x,y)=>[x[0]<y[0]?x[0]:y[0],x[1]<y[1]?x[1]:y[1]];
 const zero=int(0),one=int(1),two=int(2),half=dec(".5");
 const logUnit=x=>{
   const z=div(sub(x,one),add(x,one)), z2=mul(z,z);
   let power=z,sum=z;
   for(let k=3;k<=161;k+=2){power=mul(power,z2);sum=add(sum,div(power,int(k)));}
   const tail=div(mul(power,z2),mul(int(163),sub(one,z2)));
   return mul(two,[sum[0],sum[1]+tail[1]]);
 };
 const logtwo=logUnit(two);
 const ln=x=>{
   let k=0;
   while(x[0]>=two[0]){x=div(x,two);k++;}
   if(x[0]<scale)throw Error("range");
   return add(logUnit(x),mul(int(k),logtwo));
 };
 const exp=x=>{
   if(x[0]===0n&&x[1]===0n)return one;
   if(x[1]<=0n)return div(one,exp(sub(zero,x)));
   if(x[0]<0n)throw Error("cross");
   let k=0;
   while(x[1]>half[1]){x=div(x,two);k++;}
   let term=one,sum=one;
   for(let j=1;j<=52;j++){term=div(mul(term,x),int(j));sum=add(sum,term);}
   sum[1]+=mul(two,div(mul(term,x),int(53)))[1];
   for(let j=0;j<k;j++)sum=mul(sum,sum);
   return sum;
 };
 const pow=(x,y)=>exp(mul(ln(x),y));
 const show=x=>[floor(x[0]*10n**12n,scale).toString(),ceil(x[1]*10n**12n,scale).toString()];
 const D=dec("1.99"),cap=dec(".694"),err=dec(".00000001"),DM=sub(D,one),L=[1,3,5];
 const J={3:dec("646.38045"),5:dec("396.37253")},beta={3:dec("3.23506"),5:dec("3.47183")};
 const logs=Object.fromEntries(L.map(m=>[m,ln(int(m))]));
 function run(g,p,b,B,P){
   const F={1:zero,3:zero,5:zero},s={3:zero,5:zero},K={},l={3:dec("2.001"),5:dec("4.001")};
   for(const j of [3,5]){
     let alpha=j===3?div(two,int(99999997)):zero;
     if(B.includes(j))alpha=add(alpha,div(int(j-1),int(b-j)));
     if(P.includes(j))alpha=add(alpha,div(int(j-1),int(p-j)));
     const c=div(mul(add(one,D),J[j]),pow(add(beta[j],ln(int(4000000))),add(one,D)));
     const kj=mul(div(mul(add(dec("1.00001"),exp(sub(zero,mul(two,beta[j])))),pow(two,D)),c),exp(alpha));
     for(const m of L)if(j!==m)K[j+":"+m]=m===1?kj:div(kj,int(m-((m-1)%j===0?j:1)));
   }
   for(let n=0;n<40;n++){
     const a=mul(dec(String(g)),int(1n<<BigInt(n))),z=mul(two,a),w={3:exp(mul(l[3],s[3])),5:exp(mul(l[5],s[5]))};
     for(const m of L)for(const j of [3,5])if(j!==m){
       const k=mul(K[j+":"+m],w[j]);
       const integral=div(sub(div(one,pow(sub(a,logs[m]),DM)),div(one,pow(sub(z,logs[m]),DM))),DM);
       F[m]=add(F[m],mul(k,integral));
     }
     for(const m of [3,5]){const j=m===3?5:3;s[m]=min(cap,add(add(F[m],err),div(mul(K[j+":"+m],w[j]),pow(sub(z,logs[m]),D))));}
   }
   let upper=add(F[1],err);
   for(const j of [3,5])upper=add(upper,div(mul(K[j+":1"],exp(mul(l[j],cap))),mul(DM,pow(mul(dec(String(g)),int(1n<<40n)),DM))));
   let low=sub(logtwo,div(one,sub(exp(dec(String(g))),one)));
   for(const c of [100000000,p,b].filter(Boolean))low=sub(low,ln(div(int(c),int(c-1))));
   return {g,p,b,upper:show(upper),lower:show(low),pass:upper[1]<low[0]};
 }
 const g=dec("57.33"), L10=ln(int(10)), C=div(int(100000002),int(100000000));
 const endpoint5=add(mul(int(8),g),mul(int(3),ln(C)));
 const joint=add(mul(int(16),g),mul(int(11),ln(C)));
 const endpoint3=sub(joint,mul(int(64),L10));
 if(endpoint5[1]>=int(459)[0]||endpoint3[1]>=int(770)[0]||joint[1]>=dec("917.281")[0])throw Error("size bound");
 return {rows:rows.map(row=>run(...row)),logEndpoints:[show(endpoint5),show(endpoint3),show(joint)]};
}

const A=100000000;
const rows=[
 [57.33,null,null,[],[]],
 [57.33,A,A,[3,5],[3,5]],
 [58,A,A,[3,5],[3,5]]
];
const result=evaluateRows(rows);
if(result.rows.some(x=>!x.pass))throw Error("reciprocal bound failed");
console.log(JSON.stringify(result,null,2));
