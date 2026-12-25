#!/bin/sh
cd "$(dirname "$0")/.." || exit 2
echo "start $(date)"
md5sum verify/waist_family_check.py verify/waist_check.py verify/waist_band_check.py
start=$(date +%s)
{ time { python verify/waist_band_check.py certificates/band > logs/band_check_output.txt 2>&1; echo "exit $?" >> logs/band_check_output.txt; }; } 2> logs/band_check_time.txt
echo "reference run: $(tail -2 logs/band_check_output.txt | cut -c1-120) ($(($(date +%s) - start)) s)"
python -B tools/compare_band_with_family.py > logs/band_vs_family_source.txt 2>&1
echo "source comparison: $(sed -n 3,4p logs/band_vs_family_source.txt | cut -c1-80)"
start=$(date +%s)
{ time { python -B derive/band_centre_containment.py > derive/band_centre_containment_output.txt 2>&1; echo "exit $?" >> derive/band_centre_containment_output.txt; }; } 2> derive/band_centre_containment_time.txt
echo "containment: $(tail -2 derive/band_centre_containment_output.txt | cut -c1-160) ($(($(date +%s) - start)) s)"
python -B tools/make_band_mutations.py > /dev/null
sh tools/run_band_mutations.sh > logs/mutations/band/summary.txt 2>&1
cat logs/mutations/band/summary.txt | cut -c1-200
md5sum verify/waist_family_check.py verify/waist_check.py verify/waist_band_check.py
echo "end $(date)"
