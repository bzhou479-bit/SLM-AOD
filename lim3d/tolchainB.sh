export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 tolall.py SET_200_449
for c in AA20_full AA20_200 GH15_full; do python3 tolall.py $c ds reg dd ps xs dT db; done
python3 tolall.py SET_200 ps xs dT db ddm
