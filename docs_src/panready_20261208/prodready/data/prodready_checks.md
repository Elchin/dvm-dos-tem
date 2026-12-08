| run | CMT | template | exit | line-count FATAL | year-0 C:N | expected | NaN | AVLN end | unrooted | max 1-yr AVLN rise (yr) | stranded ORGN | humic C:N | NPP last10 | bit-identical to | differing vars |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T05_repo | 05 | T | 0 | False | 24.41 | 24.41 | 0 | 34.8 | 0.354 | 0.964 (21) | 0 | 10.7 | 79.1 | AC/T05A | 0 of 212 |
| T06_repo | 06 | T | 0 | False | 24.56 | 24.56 | 0 | 728 | 727 | 771 (11) | 672 | 44.7 | 173 | AC/T06A | 0 of 212 |
| T13_repo | 13 | T | 0 | False | 26.19 | 26.19 | 0 | 36.3 | 0.573 | 1.07 (32) | 5 | 19.8 | 165 | AC/T13A | 0 of 212 |
| T31_repo | 31 | T | 0 | False | 22.81 | 22.81 | 0 | 0.393 | 0.0197 | 0.416 (59) | 0 | 21.6 | 93 | AC/T31A | 0 of 212 |
| T50_repo | 50 | T | 0 | False | 26.63 | 26.63 | 0 | 37.4 | 0.00222 | 0.682 (39) | 282 | 68.4 | 112 | AC/T50A | 0 of 212 |
| T55_repo | 55 | T | 0 | False | 24.56 | 24.56 | 0 | 728 | 727 | 771 (11) | 672 | 44.7 | 173 | AC/T55A | 0 of 212 |
| T75_repo | 75 | T | 0 | False | 20.26 | 20.26 | 0 | 35.1 | 0.806 | 0.753 (6) | 0 | 29.1 | 159 | DK2/T75K | 0 of 212 |
| T92_repo | 92 | T | 0 | False | 21.81 | 21.81 | 0 | 38 | 0.183 | 0.698 (12) | 0 | 21.2 | 110 | DK2/T92K | 0 of 212 |
| T93_repo | 93 | T | 0 | False | 29.17 | 29.17 | 0 | 3.14 | 0.0526 | 0.472 (1) | 0 | 28.8 | 192 | DK2/T93K | 0 of 212 |
| W31_repo | 31 | W | 0 | False | 22.81 | 22.81 | 0 | 0.478 | 0.117 | 0.182 (27) | 0 | 22.5 | 104 | AC/W31A | 0 of 178 |
| W61_repo | 61 | W | 0 | False | 22.81 | 22.81 | 0 | 0.478 | 0.117 | 0.182 (27) | 0 | 22.5 | 104 | AC/W61A | 0 of 178 |
| W75_repo | 75 | W | 0 | False | 20.26 | 20.26 | 0 | 1.57 | 0.225 | 0.301 (9) | 0 | 21.3 | 177 | DK2/W75K | 0 of 178 |
| W92_repo | 92 | W | 0 | False | 21.81 | 21.81 | 0 | 1.15 | 0.0503 | 0.0772 (21) | 0 | 21.4 | 135 | DK2/W92K | 0 of 178 |
| W93_repo | 93 | W | 0 | False | 29.17 | 29.17 | 0 | 0.459 | 0.111 | 0.212 (47) | 0 | 29.9 | 191 | DK2/W93K | 0 of 178 |

| Hg-on comparison | expected | exits | nc vars | csv files | differing |
|---|---|---|---|---|---|
| PR/HG_absent_HD vs PR/HG_t2eq1_HD | identical (absent hg_t2 = explicit 1) | 0/0 | 216 | 4 | 0  |
| PR/HG_t2eq0_HD vs PR/HG_t2eq0_PR1 | identical (T1 path unchanged by this commit) | 0/0 | 214 | 4 | 0  |
| PR/HG_absent_PR1 vs PR/HG_t2eq0_PR1 | identical (old default = T1) | 0/0 | 214 | 4 | 0  |
| PR/HG_absent_HD vs PR/HG_t2eq0_HD | different (new default T2 vs T1) | 0/0 | 216 | 4 | 4 (('restart-eq.nc', 'hg_state'), ('restart-eq.nc', 'hg_thaw') missing in B, ('restart-pr.nc', 'hg_state'), ('restart-pr.nc', 'hg_thaw') missing in B) |
