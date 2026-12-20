c++ -std=c++17 -O3 ${1:-experiments/r17c/calibration/pilot3.cpp} -o /tmp/r17c_branch3
awk '$2==-1{$4=-$8-$12; $5=-$9-$13}{print}' /tmp/r17c_in2 >/tmp/r17c_in3
for k in 2 3 4 5 6; do
    echo $k
    (for i in $(seq 0 14); do if test $i = 8; then echo $k $k 0; else echo $k $k $k; fi; done; cat /tmp/r17c_in3) | time timeout 15 /tmp/r17c_branch3
done
