# gnuplot density.gp, run after audit.py. Columns keyed by name.
set datafile separator "\t"
set datafile columnheaders
set border 3 lc rgb "#64717A" lw 0.7
set tics out nomirror textcolor rgb "#26363F" scale 0.55
set grid ytics back lc rgb "#D5DDE0" lw 0.5
set style line 1 lc rgb "#007873" pt 7 ps 0.83 lw 1.8
set style line 2 lc rgb "#BE4419" pt 5 ps 0.75 lw 1.8 dt 2
set style line 3 lc rgb "#57558E" pt 9 ps 0.9 lw 1.45
set style line 4 lc rgb "#273746" pt 13 ps 0.85 lw 1.35 dt 4
set logscale x 2
set xrange [14:610]
set xtics (16,32,64,128,256,512)
set format x '%.0f'
set format y '%.0f'
set bars 0.7
set offsets 0,0,0,0
set term pdfcairo color size 9.6in,6.25in font "Helvetica,11"
do for [i=1:2] {
    if (i==1) {
        set output "density.pdf"
    } else {
        set term pngcairo size 1920,1250 font "Helvetica,22" linewidth 2 pointscale 2
        set output "density.png"
    }
    set multiplot
    do for [j=1:2] {
        name = j==1 ? "gl36" : "seed4-m5"
        set lmargin at screen (j==1 ? 0.085 : 0.575)
        set rmargin at screen (j==1 ? 0.481 : 0.97)
        set tmargin at screen 0.83
        set bmargin at screen 0.556
        set title (j==1 ? "GL36" : "ED  /  seed 4, m = 5") textcolor rgb "#142027" font (i==1 ? ",13" : ",26")
        set key at screen 0.5,0.98 center top horizontal samplen 1.7 spacing 1.1 maxrows 1
        if (j==2) { unset key }
        set logscale y 2
        if (j==1) {
            set yrange [3.3:740]
            set ytics (4,8,16,32,64,128,256,512)
            set label 1 "T = C (lazy) = 6" at first 68,11 center textcolor rgb "#273746"
        } else {
            set yrange [50:640]
            set ytics (64,128,256,512)
        }
        set ylabel "Count" textcolor rgb "#26363F"
        unset xlabel
        plot "density.tsv" u (strcol(1) eq name ? column("N") : 1/0):"lazy_B" w lp ls 3 t "B   tubes", \
             "" u (strcol(1) eq name ? column("N") : 1/0):"lazy_T" w lp ls 4 t "T   trials", \
             "" u (strcol(1) eq name ? column("N") : 1/0):"eager_C" w lp ls 2 t "C   eager", \
             "" u (strcol(1) eq name ? column("N") : 1/0):"lazy_C" w lp ls 1 t "C   lazy"
        unset label 1
        unset title
        unset key
        unset logscale y
        if (j==1) { set yrange [0:*] } else { set yrange [2550:3500] }
        set ytics autofreq
        set tmargin at screen 0.428
        set bmargin at screen 0.117
        set xlabel "HC steps  N" textcolor rgb "#26363F"
        set ylabel "Certification  (ms)" textcolor rgb "#26363F"
        if (j==1) {
            set key at screen 0.5,0.507 center top horizontal samplen 1.7
        }
        plot "density.tsv" u (strcol(1) eq name ? column("N") : 1/0):"eager_ms":"eager_lo":"eager_hi" w yerrorlines ls 2 t "Eager", \
             "" u (strcol(1) eq name ? column("N") : 1/0):"lazy_ms":"lazy_lo":"lazy_hi" w yerrorlines ls 1 t "Lazy"
    }
    unset multiplot
    unset output
}
