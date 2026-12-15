// Complementary removal of sources s with a forbidden ordinary prime
// divisor q of F(s) in (3,000,000, q_max].  No primality test on F(s).
// Build: rustc --edition=2021 -O small_chain.rs
// Run: ./small_chain 4000000000 2000000000000 300000000 8

use std::sync::atomic::{AtomicUsize,Ordering};
use std::thread;

const CUT:usize=3_000_000;
const BLOCK:usize=1_000_000_000;
const SCALE:u64=1_000_000_000_000_000_000;
const LEN:usize=1<<21;
const STRIDE:usize=1<<26;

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
fn idx(q:usize,r:usize)->usize{((r+q-1)%q)*q.div_ceil(2)%q}

struct Sieve{
    marks:Vec<(usize,usize)>,
    extra:Vec<(u32,u32,u32)>,
}
impl Sieve {
    fn new(upper:usize,qmax:usize)->Self{
        let ps=primes(qmax);
        let mut marks=Vec::new();
        let mut extra=Vec::new();
        let mut bad=vec![false;qmax+1];
        for q in ps{
            if q==2{continue}
            if q*q<=upper{marks.push((q,idx(q,0)));}
            if q%3!=1{continue}
            if q<=CUT{
                let a=root(q);
                for r in [a,q-1-a]{
                    marks.push((q,idx(q,r)));
                    for j in (r..=qmax).step_by(q){bad[j]=true}
                }
            }else if bad[q]{
                let r=root(q);
                extra.push((q as u32,idx(q,r) as u32,idx(q,q-1-r) as u32));
            }
        }
        Self{marks,extra}
    }
    fn segment(&self,lo:usize,hi:usize)->[u64;4]{
        let start=lo.div_ceil(2);
        let n=hi.div_ceil(2)-start;
        assert!(n<=STRIDE);
        let mut bits=vec![0u64;n.div_ceil(64)];
        // Each memory cell describes 64 odd candidates.
        for &(q,u,v) in &self.extra{
            let shift=q-(start%q as usize) as u32;
            for r in [u,v]{
                let mut j=shift+r;
                if j>=q {j-=q}
                while j<n as u32{
                    bits[j as usize>>6]|=1u64<<(j&63);
                    j+=q;
                }
            }
        }
        let mut row=[0u64;4];
        for first in (0..n).step_by(LEN){
            let len=LEN.min(n-first);
            let mut ok=vec![1u8;len];
            for &(q,b) in &self.marks{
                let j=(b+q-(start+first)%q)%q;
                for k in (j..len).step_by(q){ok[k]=0;}
            }
            for (j,yes) in ok.into_iter().enumerate(){
                if yes==0{continue}
                let k=j+first;
                let s=(2*(start+k)+1) as u64;
                let w=SCALE.div_ceil(s-1);
                row[0]+=1;row[1]+=w;
                if bits[k>>6]>>(k&63)&1==1{row[2]+=1;row[3]+=w;}
            }
        }
        row
    }
    fn run(&self,lo:usize,hi:usize,workers:usize)->Vec<[u64;4]>{
        let n=(hi-lo).div_ceil(BLOCK);
        let per=BLOCK.div_ceil(2*STRIDE);
        let next=AtomicUsize::new(0);
        let mut result=vec![[0u64;4];n];
        thread::scope(|scope|{
            let h:Vec<_>=(0..workers).map(|_|scope.spawn(||{
                let mut parts=Vec::new();
                loop{
                    let k=next.fetch_add(1,Ordering::Relaxed);
                    if k>=n*per{return parts}
                    let a=lo+k/per*BLOCK;
                    let b=a+2*STRIDE*(k%per);
                    let end=hi.min(a+BLOCK).min(b+2*STRIDE);
                    if b<end{parts.push((k/per,self.segment(b,end)));}
                }
            })).collect();
            for handle in h{
                for (i,r) in handle.join().unwrap(){
                    for j in 0..4{result[i][j]+=r[j];}
                }
            }
        });
        result
    }
}
fn main(){
    assert!(usize::BITS>=64);
    let args:Vec<usize>=std::env::args().skip(1).map(|x|x.parse().unwrap()).collect();
    assert!(args.len()==4,"expected lo hi qmax workers");
    let (lo,hi,limit,workers)=(args[0],args[1],args[2],args[3]);
    assert!(1_000_000_000<=lo && lo<hi && hi<=CUT*CUT && workers>=1);
    assert!(CUT<limit && limit<=500_000_000);
    let sieve=Sieve::new(hi,limit);
    eprintln!("q_max={}, forbidden_primes={}",limit,sieve.extra.len());
    println!("lo,hi,baseline_count,baseline_weight,marked_count,marked_weight");
    for a in (lo..hi).step_by(20*BLOCK){
        let b=hi.min(a+20*BLOCK);
        for (i,r) in sieve.run(a,b,workers).iter().enumerate(){
            let l=a+i*BLOCK;
            println!("{},{},{},{},{},{}",l,b.min(l+BLOCK),r[0],r[1],r[2],r[3]);
        }
    }
}

#[cfg(test)]
mod tests{
    use super::*;
    #[test]
    fn direct_check(){
        let limit=6_000_000;
        let table=Sieve::new(5_100_000_000,limit);
        let ps=primes(limit);
        let mut seen=0u64;
        for (a,b) in [(4_000_000_000,4_000_055_201),(5_000_000_003,5_000_051_502)]{
            let mut r=[0u64;4];
            for i in a+1..=b{
                let x=i as u128;
                let f=x*x+x+1;
                if ps.iter().take_while(|&&q|q<=CUT)
                    .any(|&q|i%q==0 || (q>3 && f%q as u128==0)){continue}
                let w=SCALE.div_ceil(i as u64-1);
                r[0]+=1;r[1]+=w;
                if ps.iter().rev().take_while(|&&q|q>CUT)
                    .any(|&q|f%q as u128==0 &&
                         ps.iter().take_while(|&&p|p<=CUT).any(|&p|p>3 && (q*q+q+1)%p==0)){
                    r[2]+=1;r[3]+=w;
                }
            }
            assert_eq!(r,table.segment(a,b));
            seen+=r[2];
        }
        assert!(seen>0);
    }
}
