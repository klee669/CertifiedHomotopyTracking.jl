from pathlib import Path
import sys

def edit(file, key, insert):
    p = Path(file)
    s = p.read_text()
    assert s.count(key) == 1, (file, key)
    p.write_text(s.replace(key, insert))

if sys.argv[1] == 'rust':
    k = 'fn distort(sys: &Self::Sys, params: &Self::S, pt: &ProjectivePoint<VecS>, mat: &Self::MatC, rad: f64) -> VecS {'
    edit('src/traits/track/distort.rs', k, k+'\n        crate::GL_Z.fetch_add(1,std::sync::atomic::Ordering::Relaxed);')
    p = Path('src/lib.rs')
    p.write_text(p.read_text()+'\npub static GL_Z: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);\n')
    edit('src/main.rs','flint_cleanup();','flint_cleanup(); eprintln!("GL_DISTORT {}", algpath::GL_Z.load(std::sync::atomic::Ordering::Relaxed));')
else:
    k = 'function evaluate_Jac(sys::SpecializedHomotopy, x, t)'
    edit('src/internals/systems.jl', k, '''const GL_COUNT = Ref(false)
const GL_J = Threads.Atomic{Int}(0)
const GL_TM = Threads.Atomic{Int}(0)
'''+k+'''
    if GL_COUNT[]
        Threads.atomic_add!(GL_J,1)
        (t isa TaylorModel3 || first(x) isa TaylorModel3) && Threads.atomic_add!(GL_TM,1)
    end''')
