"""Generate a small patch against algpath af0f7d8. One process per single-root run."""
from pathlib import Path
import difflib, subprocess
def patch(path, replacements):
    a=subprocess.check_output(["git","show","af0f7d891710f9ac097fefc7138b34198f4365a9:"+path], text=True)
    b=a
    for needle,repl in replacements:
        assert b.count(needle)==1,needle
        b=b.replace(needle,repl)
    print(''.join(difflib.unified_diff(a.splitlines(True), b.splitlines(True), 'a/'+path, 'b/'+path)),end='')
patch("src/traits/track/extend.rs",[
    ("pub trait Extend {", """use std::sync::atomic::{AtomicUsize,Ordering};
pub static BUILDS: AtomicUsize = AtomicUsize::new(0);
pub static TRIALS: AtomicUsize = AtomicUsize::new(0);

pub trait Extend {"""),
    ("            // Compute Krawczyk's operator with Tms","""            BUILDS.fetch_add(1, Ordering::Relaxed);
            // Compute Krawczyk's operator with Tms"""),
    ("                if krawczyk.enclosure(domain).mag() <= 0.875 {","""                TRIALS.fetch_add(1, Ordering::Relaxed);
                if krawczyk.enclosure(domain).mag() <= 0.875 {""")
])
patch("src/traits/track_from_config.rs",[
    ("    RT: Zero,\n    MatCT: Debug,", "    RT: Zero,\n    CT: 'static,\n    MatCT: Debug,"),
    ("        let mut iter_list: Vec<i64> = Vec::new();", """        // Emit diagnostics only after both timers stopped.
        fn dump(x: &flint::Arb) -> String {
            unsafe {
                let ptr = flint3_sys::arb_dump_str(&x.0);
                let out = std::ffi::CStr::from_ptr(ptr).to_str().unwrap().to_owned();
                flint3_sys::flint_free(ptr.cast());
                out
            }
        }
        if let Ok((first, Ok((last, _, _)))) = &allresults[0] {
            for mb in [first, last] {
                let mut coords = Vec::new();
                for i in 0..mb.pt.coord.len() {
                    let scalar = &mb.pt.coord[i] as &dyn std::any::Any;
                    let z = scalar.downcast_ref::<Acb>().unwrap();
                    coords.push([dump(z.re()),dump(z.im())]);
                }
                println!("BOX {}",serde_json::json!({"j":mb.pt.chart,"r":mb.rad,"x":coords}));
            }
        }
        use crate::traits::track::extend::{BUILDS, TRIALS};
        println!("AUDIT {} {}", BUILDS.load(std::sync::atomic::Ordering::Relaxed),
                 TRIALS.load(std::sync::atomic::Ordering::Relaxed));
        let mut iter_list: Vec<i64> = Vec::new();""")
])
