// Additional two-step exclusions for restrained odd perfect numbers.
// Build: rustc --edition=2021 -O prime_chain.rs
// Run:   ./prime_chain 4000000000 500000000000 10
// Output is per block (lo,hi]. All square roots and divisions are integral.

use std::sync::atomic::{AtomicUsize,Ordering};
use std::thread;

const CUT:usize=3_000_000;
const BLOCK:usize=1_000_000_000;
const LEN:usize=1<<21;
const SCALE:u64=1_000_000_000_000_000_000;
const LIMIT:usize=500_000_000_000;
const BASES:[u128;12]=[2,3,5,7,11,13,17,19,23,29,31,37];

// Two radix-2^40 digits for a number < 2^78.
// For each REDC step t+a_i*b+u*n < 3*2^40*n < 2^120.
const SHIFT:u32=40;
const MASK:u128=(1<<SHIFT)-1;
struct Mont { n:u128, inv:u128, one:u128 }
impl Mont {
    fn new(n:u128)->Self {
        assert!(n%2==1 && n>41 && n < 1<<78);
        let mut inv=1u64;
        for _ in 0..6 {
            inv=inv.wrapping_mul(2u64.wrapping_sub((n as u64).wrapping_mul(inv)));
        }
        Self {n,inv:inv.wrapping_neg() as u128 & MASK,one:(1u128<<80)%n}
    }
    #[inline(always)]
    fn mul(&self,a:u128,b:u128)->u128{
        let mut t=0;
        for digit in [a&MASK,a>>SHIFT] {
            t+=digit*b;
            t+=((t&MASK)*self.inv&MASK)*self.n;
            t>>=SHIFT;
        }
        if t>=self.n {t-self.n} else {t}
    }
    #[inline]
    fn power(&self,base:u128,e:u128)->u128{
        // base <= 37, e > 0
        let b=(self.one*base)%self.n;
        let mut x=b;
        for i in (0..127-e.leading_zeros()).rev() {
            x=self.mul(x,x);
            if e>>i&1==1 {x=self.mul(x,b);}
        }
        x
    }
    fn strong(&self,base:u128)->bool {
        let twos=(self.n-1).trailing_zeros();
        let mut x=self.power(base,(self.n-1)>>twos);
        if x==self.one || x==self.n-self.one {return true}
        for _ in 1..twos {
            x=self.mul(x,x);
            if x==self.n-self.one {return true}
            if x==self.one {break}
        }
        false
    }
}
fn prime(n:u128)->bool{
    // Sorenson-Webster's smallest strong pseudoprime for the first 12 primes.
    assert!(n<318_665_857_834_031_151_167_461);
    let m=Mont::new(n);
    BASES.iter().all(|&b| m.strong(b))
}

fn primes(n:usize)->Vec<usize>{
    let mut keep=vec![true;n+1];
    for q in 2..=n.isqrt(){
        if keep[q]{for j in (q*q..=n).step_by(q){keep[j]=false}}
    }
    (2..=n).filter(|&i|keep[i]).collect()
}
fn root(q:usize)->usize{
    for mut g in 2..q{
        let mut e=(q-1)/3;
        let mut z=1;
        while e>0{
            if e%2==1{z=z*g%q;}
            e/=2;
            g=g*g%q;
        }
        if z!=1{assert_eq!((z*z+z+1)%q,0);return z}
    }
    unreachable!()
}

struct Sieve{
    marks:Vec<(usize,usize)>,
    tests:Vec<(u64,u64,u64)>,
}
impl Sieve {
    fn new(upper:usize)->Self{
        let mut marks=Vec::new();
        let mut tests=Vec::new();
        for q in primes(CUT){
            if q==2{continue}
            // index i = (s-1)/2 for the odd s. Solve 2*i+1 = residue mod q.
            let mut push=|r:usize| marks.push((q,((r+q-1)%q)*q.div_ceil(2)%q));
            if q*q<=upper{push(0);}
            let (u,v)=if q%3==1{
                let r=root(q);
                push(r);push(q-1-r);
                (r,q-1-r)
            }else{(q,q)};
            if q%3==1 && q<=3000 {tests.push((q as u64,u as u64,v as u64));}
        }
        Self{marks,tests}
    }
    fn cannot_be_ordinary(&self,t:u128)->bool{
        for &(q,r1,r2) in &self.tests{
            let r=(t%q as u128) as u64;
            if r==r1 || r==r2 {return true}
        }
        false
    }
    fn segment(&self,lo:usize,hi:usize)->[u64;4]{
        // Exclusive lower endpoint. The first odd number above lo is 2*start+1.
        let start=lo.div_ceil(2);
        let n=hi.div_ceil(2)-start;
        let mut ok=vec![1u8;n];
        for &(q,b) in &self.marks{
            let j=(b+q-start%q)%q;
            for k in (j..n).step_by(q){ok[k]=0;}
        }
        let mut row=[0u64;4];
        for (j,yes) in ok.into_iter().enumerate(){
            if yes==0{continue}
            let s=(2*(start+j)+1) as u128;
            let w=SCALE.div_ceil(s as u64-1);
            row[0]+=1;row[1]+=w;
            let f=s*s+s+1;
            let t=if f%3==0{f/3}else{f};
            if self.cannot_be_ordinary(t) && prime(t){
                row[2]+=1;row[3]+=w;
            }
        }
        row
    }
    fn run(&self,lo:usize,hi:usize,workers:usize)->[u64;4]{
        let next=AtomicUsize::new(lo);
        let sum=|mut r:[u64;4],s:[u64;4]|{
            for j in 0..4{r[j]+=s[j];}
            r
        };
        thread::scope(|scope|{
            let h:Vec<_>=(0..workers).map(|_|scope.spawn(||{
                let mut r=[0u64;4];
                loop{
                    let a=next.fetch_add(2*LEN,Ordering::Relaxed);
                    if a>=hi{return r}
                    r=sum(r,self.segment(a,hi.min(a+2*LEN)));
                }
            })).collect();
            h.into_iter().map(|x|x.join().unwrap()).fold([0u64;4],sum)
        })
    }
}
fn main(){
    assert!(usize::BITS>=64);
    let args:Vec<usize>=std::env::args().skip(1).map(|x|x.parse().unwrap()).collect();
    assert!(args.len()==3,"expected lo hi workers");
    let (lo,hi,workers)=(args[0],args[1],args[2]);
    assert!(1_000_000_000<=lo && lo<hi && hi<=LIMIT && workers>=1);
    let sieve=Sieve::new(hi);
    println!("lo,hi,baseline_count,baseline_weight,marked_count,marked_weight");
    for a in (lo..hi).step_by(BLOCK){
        let b=hi.min(a+BLOCK);
        let r=sieve.run(a,b,workers);
        println!("{},{},{},{},{},{}",a,b,r[0],r[1],r[2],r[3]);
    }
}

#[cfg(test)]
mod tests{
    use super::*;
    fn naive_pow(mut a:u128,mut e:u128,n:u128)->u128{
        let mut r=1;
        let mul=|mut x:u128,mut y:u128|{
            let mut m=0;
            while y!=0{
                if y&1==1{m=(m+x)%n;}
                x=(x+x)%n;
                y>>=1;
            }
            m
        };
        while e!=0{
            if e&1==1{r=mul(r,a);}
            a=mul(a,a);
            e>>=1;
        }
        r
    }
    #[test]
    fn montgomery_matches_doubling(){
        for n in [43,341,1_000_000_007,18_446_744_073_709_551_557, 10u128.pow(22)+303,
                  (1<<78)-7,500_000_000_000u128.pow(2)+500_000_000_001]{
            let m=Mont::new(n);
            for a in BASES{
                for e in [1,2,499,n-1,(n-1)>>((n-1).trailing_zeros())]{
                    assert_eq!(m.mul(m.power(a,e),1),naive_pow(a,e,n));
                }
            }
        }
    }
    #[test]
    fn small_primality(){
        let ps=primes(100000);
        for n in (43..100000).step_by(2){
            assert_eq!(prime(n as u128),ps.binary_search(&n).is_ok());
        }
        assert!(!prime(3_825_123_056_546_413_051));
    }
    #[test]
    fn compare_naive_progressions(){
        let ps=primes(CUT);
        let table=Sieve::new(5_100_000_000);
        for (a,b) in [(4_000_000_000,4_000_001_201),(5_000_000_003,5_000_001_502)]{
            let mut r=[0u64;4];
            for i in a+1..=b{
                let x=i as u128;
                let f=x*x+x+1;
                if ps.iter().any(|&q| i%q==0 || (q>3 && f%q as u128==0)){continue}
                let t=if f%3==0{f/3}else{f};
                let w=SCALE.div_ceil(i as u64-1);
                r[0]+=1;r[1]+=w;
                if prime(t) && ps.iter().filter(|&&q|q>3 && q<=3000)
                    .any(|&q| {let a=t%q as u128;(a*a+a+1)%q as u128==0})
                    {
                        r[2]+=1;r[3]+=w;
                    }
            }
            assert_eq!(r,table.segment(a,b));
        }
    }
}
