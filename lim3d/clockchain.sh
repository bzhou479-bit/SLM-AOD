export OMP_NUM_THREADS=1
for c in SET_full SET_200 SET_full763 SET_200_449 AA15_200 AA15_full GH15_full; do python3 clock.py $c; done
