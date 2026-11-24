# The comparisons of the benchmark models: bash notes/reports/compare_groups.sh <1..10> [<run tag>]
# <run tag> is the folder of the run inside every model folder and the ending of the comparison folder
# (default full_v0.9.8: the runs at 1 Myr steps made with plateqc 0.9.8). A comparison is made on the criteria and
# times its runs have in common, so each group holds the models that span its ages.
R=results
T=${2:-full_v0.9.8}
S=$T; [ "$T" = full ] && S=full_v0.9.0
C="$R/Cao2024_continents/$T $R/Muller2025_continents/$T"
F="$R/Cao2024/$T $R/Muller2025/$T"
P="$R/ScoteseWright2018/$T $R/Scotese2016/$T $R/TorsvikCocks2017/$T $R/Wu2024/$T"      # rotations and continents only, Phanerozoic
LB=""; [ -d "$R/Li2023_Ib/$T" ] && LB="$R/Li2023_Ib/$T"                                  # the second scenario of Li2023, if it was run
case $1 in
1) python3 -m plateqc compare $C $P --out $R/compare/1_continents_0-540Ma_$S;;
2) python3 -m plateqc compare $C $R/Zahirovic2022_continents/$T $P $R/Domeier2014_continents/$T --out $R/compare/2_continents_250-410Ma_$S;;
3) python3 -m plateqc compare $C $R/Li2023_continents/$T $R/Scotese2016/$T --out $R/compare/3_continents_541-750Ma_$S;;
4) python3 -m plateqc compare $C $R/Li2023_continents/$T --out $R/compare/4_continents_541-1800Ma_$S;;
5) python3 -m plateqc compare $F $R/Zahirovic2022/$T $R/Corcho2026/$T --out $R/compare/5_fullplate_0-410Ma_$S;;
6) python3 -m plateqc compare $F $R/Zahirovic2022/$T $R/Domeier2014/$T --out $R/compare/6_fullplate_250-410Ma_$S;;
7) python3 -m plateqc compare $R/Muller2025/$T $R/Cao2024/$T --out $R/compare/Muller2025_vs_Cao2024_$S;;
8) python3 -m plateqc compare $C $R/Zahirovic2022_continents/$T $P --out $R/compare/8_continents_0-410Ma_$S;;
9) python3 -m plateqc compare $F $R/Li2023/$T $LB --out $R/compare/9_fullplate_541-1800Ma_$S;;
10) python3 -m plateqc compare $F $R/Zahirovic2022/$T $R/Corcho2026/$T $R/Tomopac2/$T --out $R/compare/10_fullplate_0-250Ma_$S;;
esac 2>&1 | grep -v "gplately - ERROR"
