use algpath::{flint::{Acb, Arb},precision_ctx::set_prec,traits::{Interval,num::MulWithRop}};
use std::{hint::black_box,time::Instant};
fn main() {
  for bits in [53,128,256] {
    set_prec(bits);
    let e=Acb::square(2f64.powi(-40));
    let x=Acb::from_re_im(&Arb::from(1.25),&Arb::from(-0.75))+&e;
    let y=Acb::from_re_im(&Arb::from(-0.5),&Arb::from(1.125))+&e;
    let mut z=Acb::default();
    for rep in 0..8 {
      let tic=Instant::now();
      for _ in 0..200000 {black_box(&x).mul_with_rop(black_box(&y),black_box(&mut z));}
      println!("KERNEL rust {} {} {} {:?}",bits,rep,tic.elapsed().as_nanos() as f64/200000.,z);
    }
  }
}
