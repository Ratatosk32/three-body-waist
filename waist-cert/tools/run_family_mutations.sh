#!/bin/sh
cd "$(dirname "$0")/.." || exit 2
M=logs/mutations/family
C=$M/certificates
V=verify/waist_family_check.py
note() {
    python -c "import json,sys;print(json.load(open('$M/NOTES.json'))[sys.argv[1]])" "$1"
}
run() {
    name=$1; log=$2; checker=$3; shift 3
    {
        echo "mutation $name: $(note "$name")"
        echo "\$ python $checker $*"
        start=$(date +%s)
        python -u "$checker" "$@" 2>&1
        echo "exit code $? ($(($(date +%s) - start)) s); a mutation is rejected when the exit code is 1 and the last line is CHECK F FAIL"
    } > "$M/$log.log"
    echo "$log: $(grep -E '^CHECK F' "$M/$log.log" | tail -1 | cut -c1-240)"
}
deriv() {
    name=$1; checker=$2
    {
        echo "mutation $name: $(note "$name")"
        echo "\$ python derive/family_deriv_containment.py --checker $checker"
        start=$(date +%s)
        python -u derive/family_deriv_containment.py --checker "$checker" 2>&1
        echo "exit code $? ($(($(date +%s) - start)) s); a mutation is rejected when the exit code is 1 and the last line is DERIVATIVE CONTAINMENT FAIL"
    } > "$M/${name}_deriv.log"
    echo "${name}_deriv: $(grep -E '^DERIVATIVE' "$M/${name}_deriv.log" | tail -1)"
}
for name in ${*:-f1 f2 f3 f4 f4b f5 f5b f5c f6 f7}; do
    case $name in
        f1) run f1_mass_split_gap f1_mass_split_gap $M/checker_f1_mass_split_gap/$V certificates/family --entries 0 ;;
        f2) deriv f2_dm3_wrong_sign $M/checker_f2_dm3_wrong_sign/$V
            run f2_dm3_wrong_sign f2_dm3_wrong_sign_checker $M/checker_f2_dm3_wrong_sign/$V certificates/family --entries 0 ;;
        f3) deriv f3_dV_term_dropped $M/checker_f3_dV_term_dropped/$V
            run f3_dV_term_dropped f3_dV_term_dropped_checker $M/checker_f3_dV_term_dropped/$V certificates/family --entries 0 ;;
        f4) run f4_tau_corrupted f4_tau_corrupted $V $C/f4_tau_corrupted --entries 0 ;;
        f4b) run f4b_tau_corrupted_no_rehash f4b_tau_corrupted_no_rehash $V $C/f4b_tau_corrupted_no_rehash --entries 0 ;;
        f5) run f5_manifest_gap f5_manifest_gap $V $C/f5_manifest_gap --entries none ;;
        f5b) run f5b_manifest_tiny_gap f5b_manifest_tiny_gap $V $C/f5b_manifest_tiny_gap --entries none ;;
        f5c) run f5c_manifest_overlap f5c_manifest_overlap $V $C/f5c_manifest_overlap --entries none ;;
        f6) run f6_below_mstar f6_below_mstar $V $C/f6_below_mstar --entries 0 ;;
        f7) run f7_forged_entry f7_forged_entry $V $C/f7_forged_entry --entries 20 ;;
    esac
done
