# Run in trace_density after compare.py.
if (!exists("input")) input = "four_paths.tsv"
if (!exists("prefix")) prefix = "four_paths"
set datafile separator "\t"
set datafile columnheaders
array tags[4] = ["gl36","dense5d4","kat7","seed4-m5"]
array titles[4] = ["Dense Newton (4, 3)","Dense (5, 4)","Katsura-7","ED (seed 4, m = 5)"]
set border 3 lc rgb "#809097" lw 0.8
set tics nomirror out textcolor rgb "#273643" scale 0.5
set grid ytics back lc rgb "#D9DFE2" lw 0.55
set style line 1 lc rgb "#007971" pt 7 ps 0.8 lw 2
set style line 2 lc rgb "#C65018" pt 5 ps 0.76 lw 2 dt 2
set style line 3 lc rgb "#715391" pt 9 ps 0.95 lw 1.75
set style line 4 lc rgb "#334961" pt 13 ps 0.95 lw 1.5 dt 4
set logscale x 2
set xrange [13.8:625]
set xtics (16,32,64,128,256,512)
set format x "%.0f"
set bars 0.65
do for [i=1:2] {
    if (i==1) {
        set term pdfcairo color size 13in,6.5in font "Helvetica,11"
        set output prefix.".pdf"
    } else {
        set term pngcairo size 1950,975 font "Helvetica,17" linewidth 1.6 pointscale 1.55
        set output prefix.".png"
    }
    set multiplot
    set label 10 "Trace density and certification work" at screen 0.016,0.96 left font (i==1?",16":",25") tc rgb "#122C40"
    set label 11 "One path per system. Points are medians of four runs; bars span the observed range. Timings exclude HC generation and setup." at screen 0.016,0.033 left tc rgb "#46515D"
    do for [j=1:4] {
        name = tags[j]
        set lmargin at screen 0.061 + (j-1)*0.242
        set rmargin at screen 0.255 + (j-1)*0.242
        set tmargin at screen 0.826
        set bmargin at screen 0.565
        set title titles[j] textcolor rgb "#122C40" font (i==1?",12":",19")
        set logscale y 2
        set yrange [3.3:690]
        set ytics (4,8,16,32,64,128,256,512)
        if (j==1) {
            set ylabel "Count" textcolor rgb "#273643"
            set key at screen 0.982,0.96 right center horizontal samplen 1.5 maxrows 1
            set label 1 "T = C (lazy)" at first 76,12 center textcolor rgb "#334961"
        }
        plot input u (strcol(1) eq name ? column("N") : 1/0):"lazy_B" w lp ls 3 t "B   tubes", \
             "" u (strcol(1) eq name ? column("N") : 1/0):"lazy_T" w lp ls 4 t "T   trials", \
             "" u (strcol(1) eq name ? column("N") : 1/0):"eager_C" w lp ls 2 t "C   eager", \
             "" u (strcol(1) eq name ? column("N") : 1/0):"lazy_C" w lp ls 1 t "C   lazy"
        unset key
        unset label 1
        unset label 10
        unset label 11
        unset ylabel
        unset title
        unset logscale y
        set tmargin at screen 0.443
        set bmargin at screen 0.146
        set yrange [0:*]
        set ytics autofreq
        set xlabel "HC steps  N" textcolor rgb "#273643"
        if (j==1) {
            set ylabel "Certification (ms)" textcolor rgb "#273643"
            set key at screen 0.52,0.493 center center horizontal samplen 1.6
        }
        plot input u (strcol(1) eq name ? column("N") : 1/0):"eager_ms":"eager_lo":"eager_hi" w yerrorlines ls 2 t "Eager", \
             "" u (strcol(1) eq name ? column("N") : 1/0):"lazy_ms":"lazy_lo":"lazy_hi" w yerrorlines ls 1 t "Lazy"
        unset key
        unset xlabel
        unset ylabel
    }
    unset multiplot
    unset output
}
