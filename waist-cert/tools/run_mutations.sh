#!/bin/sh
cd "$(dirname "$0")/.." || exit 2
M=logs/mutations
C=$M/certificates
run() {
    name=$1; checker=$2; shift 2
    log=$M/$name.log
    {
        echo "mutation $name: $(python -c "import json,sys;print(json.load(open('$C/NOTES.json'))[sys.argv[1]])" "${name%%_*}")"
        echo "\$ python $checker $*"
        start=$(date +%s)
        python -u "$checker" "$@" 2>&1
        echo "exit code $? ($(($(date +%s) - start)) s); a mutation is rejected when the exit code is 1 and the last checker line is CHECK ALL FAIL"
    } > "$log"
    echo "$name: $(grep -E '^CHECK ' "$log" | tail -1 | cut -c1-220)"
}
V=verify/waist_check.py
run m1_coef_perturbed $V $C/m1_coef_perturbed $M/run_mut --triples 1_0.5_0.45
run m2_t0_raised $V $C/m2_t0_raised $M/run_mut --triples 1_0.5_0.45
run m3_Q_shrunk $V $C/m3_Q_shrunk $M/run_mut --triples 1_0.5_0.45
run m4_mass_changed $V $C/m4_mass_changed $M/run_mut --triples 1_0.5_0.45
run m5_wrong_hash $V $C/m5_wrong_hash $M/run_mut
run m6_pole_term_removed $V $C/m6_pole_term_removed $M/run_mut --triples 1_0.2_0.19
run m7_stutter_beyond_endpoint $V $C/m7_stutter_beyond_endpoint $M/run_mut --triples 1_1_2 --stages AE
run m7b_stutter_long_side $V $C/m7b_stutter_long_side $M/run_mut --triples 1_1_2 --stages AE
run m8_box_deleted $V certificates $M/run_m8 --triples 1_0.5_0.45 --stages AD
run m9_collision_in_Q $V $C/m9_collision_in_Q $M/run_mut --triples 1_1_0.6
run m10_C_root_box_dropped $M/checker_m10/verify/waist_check.py certificates $M/run_mut --triples 1_0.5_0.45 --stages AC
