#!/bin/sh
cd "$(dirname "$0")/.." || exit 2
M=logs/mutations/band
C=$M/certificates
V=verify/waist_band_check.py
note() {
    python -c "import json,sys;print(json.load(open('$M/NOTES.json'))[sys.argv[1]])" "$1"
}
run() {
    name=$1; checker=$2; certs=$3
    {
        echo "mutation $name: $(note "$name")"
        echo "\$ python $checker $certs"
        start=$(date +%s)
        python -B -u "$checker" "$certs" 2>&1
        code=$?
        echo "exit code $code ($(($(date +%s) - start)) s); a mutation is rejected when the exit code is 1 and the last line is CHECK G FAIL"
    } > "$M/$name.log"
    echo "$name: $(grep -E '^CHECK G' "$M/$name.log" | tail -1 | cut -c1-240)"
}
contain() {
    name=$1; checker=$2
    {
        echo "mutation $name: $(note "$name")"
        echo "\$ python derive/band_centre_containment.py --checker $checker"
        start=$(date +%s)
        python -B -u derive/band_centre_containment.py --checker "$checker" 2>&1
        code=$?
        echo "exit code $code ($(($(date +%s) - start)) s); the mutant is rejected by the containment test when the exit code is 1 and the last line is CENTRE CONTAINMENT FAIL"
    } > "$M/$name.contain.log"
    echo "$name containment: $(grep -E '^CENTRE CONTAINMENT' "$M/$name.contain.log" | tail -1 | cut -c1-240)"
}
for name in ${*:-g1_p20_plus_0.3 g2_A057 g3_upper_below_mstar g3b_claim_below_mstar g4_odd_xi_term g4b_odd_eta_term g4c_unequal_masses g5a_centre_leaves_dropped g5b_centre_leaf_dropped g5c_set_aside_larger g6_hash_corrupted rA_third_order_factor rB1_B0_larger_in_G3 rB2_B0_shrunk_in_G3_eval rC_det_sign rD_J2_sq_xx rF_G3_midpoint_mass_only}; do
    case $name in
        g5*) run "$name" "$M/checker_$name/$V" certificates/band ;;
        r*)
            run "$name" "$M/checker_$name/$V" certificates/band
            contain "$name" "$M/checker_$name/$V" ;;
        *) run "$name" "$V" "$C/$name" ;;
    esac
done
