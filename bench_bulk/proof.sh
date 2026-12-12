set -eu
tag=$1
out="results/$tag/checks"
mkdir -p "$out"
echo "start $tag"
/usr/bin/time -f '%M' -o "$out/combined.rss" taskset -c "$CORE" julia --project=. bench_bulk/proof.jl "$tag" paired > "$out/run.log" 2>&1 || {
  tail -80 "$out/run.log"
  exit 1
}
tail -4 "$out/run.log"
