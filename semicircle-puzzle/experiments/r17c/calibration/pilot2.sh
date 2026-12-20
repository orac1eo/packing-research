set -e
PYTHONPATH=experiments OPENBLAS_NUM_THREADS=1 .venv/bin/python experiments/r17c/calibration/cal2.py > /tmp/r17c_in2
for k in 2 3 4 6 8; do
    echo $k
    (for i in $(seq 0 14); do if test $i = 8; then echo $k $k 0; else echo $k $k $k; fi; done; cat /tmp/r17c_in2) | time timeout 10 /tmp/r17c_branch
done
