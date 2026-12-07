// Run with Node.js. Bit orders follow the class arrays.
const T5 = [11, 71, 41, 101], T3 = [19, 49, 79, 109];
function profiles(types, modulus) {
  const table = {};
  for (let mask = 0; mask < 16; mask++) {
    let residue = 1;
    types.forEach((p, i) => {
      if (mask >> i & 1) residue = residue * p % modulus;
    });
    (table[residue] ??= []).push(mask);
  }
  if (Object.values(table).length !== 8 ||
      Object.values(table).some(pair => pair.length !== 2 || (pair[0] ^ pair[1]) !== 15)) {
    throw Error("unexpected parity kernel");
  }
  return table;
}
const five = profiles(T5, 24), three = profiles(T3, 120);
const phi3 = x => x*x + x + 1n;
const phi5 = x => x**4n + x**3n + x*x + x + 1n;
const phi10 = x => x**4n - x**3n + x*x - x + 1n;
const gcd = (a, b) => b ? gcd(b, a % b) : a;

let modularChecks = 0;
for (let q = 7n; q <= 3000n; q += 2n) {
  if (gcd(q, 120n) !== 1n) continue;
  for (const u of [1n, 3n, 5n, 7n, 11n, 13n, 15n, 25n]) {
    const x = q**u;
    const fiveResidue = q%3n === 1n ? (q%4n === 1n ? 5n : 17n) : (q%4n === 1n ? 13n : 1n);
    if (phi5(x) % 24n !== fiveResidue ||
        (q%3n === 1n && q%4n === 1n && phi10(x)%24n !== 1n) ||
        (q%15n === 11n && (phi3(x)%5n !== 3n || phi3(x)%3n !== 1n || phi3(x)%8n !== (q+2n)%8n))) {
      throw Error("modular identity");
    }
    modularChecks++;
  }
}
const fixtures = [
  [37n, phi5, [11n, 41n, 4271n], T5, 24, five, []],
  [499n, phi5, [11n, 101n, 55918991n], T5, 24, five, []],
  [3461n, phi3, [13n, 619n, 1489n], T3, 120, three, [13n]],
  [4481n, phi3, [13n, 709n, 2179n], T3, 120, three, [13n]]
];
const outputs = fixtures.map(([q, phi, factors, types, m, table, distinguished]) => {
  if (factors.reduce((a, b) => a * b, 1n) !== phi(q)) throw Error("factorization");
  for (const p of factors) {
    for (let d = 2n; d*d <= p; d++) if (p%d === 0n) throw Error("composite fixture");
  }
  const ordinary = factors.filter(p => !distinguished.includes(p));
  let mask = 0, residue = 1;
  for (const factor of ordinary) {
    const i = types.indexOf(Number(factor % 120n));
    if (i < 0) throw Error("unlisted class");
    mask ^= 1 << i;
    residue = residue * Number(factor % BigInt(m)) % m;
  }
  if (!table[residue].includes(mask)) throw Error("parity mismatch");
  return { q: String(q), residue, mask };
});
if ((41 * 101) % 24 === 1 || five[1].filter(mask => (mask & 3) === 0).join() !== "0") throw Error("even-block negative control");

// Exact quotients over divisors reconstruct pure layers independently of residue tables.
const polys = [[5,phi5,24n],[5,phi10,24n],[3,phi3,120n]];
let pureChecks = 0;
for (const [ell, poly, mod] of polys) for (let p = 7n; p < 140n; p+=2n) {
  if (gcd(p,120n)!==1n) continue;
  if (poly===phi10 && (p%3n!==1n || p%4n!==1n)) continue;
  if (ell===3 && ![11n,14n].includes(p%15n)) continue;
  for (const depth of [1,2]) {
    const pure = new Map();
    for(let d=1;d<=75;d+=2) {
      if(d%ell===0)continue;
      let value=poly(p**(BigInt(ell**(depth-1)*d)));
      for(const [s,v] of pure)if(d%s===0){
        if(value%v!==0n)throw Error("pure layer divisibility");
        value/=v;
      }
      pure.set(d,value);
      if(d>1 && value%mod!==1n)throw Error("pure layer residue");
      pureChecks++;
    }
  }
}
const evenParity = [[1,0],[5,8],[13,12],[17,4]];
for (const [b,expected] of evenParity)
  if (five[b].filter(mask=>(mask&3)===0).join()!==String(expected))throw Error("exception parity");

console.log(JSON.stringify({five,three,modularChecks,pureChecks,outputs},null,2));
