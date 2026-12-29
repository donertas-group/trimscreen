#!/usr/bin/env python3
import argparse
import itertools
import pandas as pd
import os
import sys
import numpy as np

########## Introduction ###########
# The mandatory inputs (marker_size_min, minimum_overlap, interval, read_length, FW_primer_len, RV_primer_len) are required.
# The optional inputs (trunclenf_range, trunclenr_range) will override the mandatory logic if both are provided.
# The output is the same in both cases: a summary_params_settings.csv file.

#Mandatory algorithm (default):

#python script.py --marker_size_min 250 --minimum_overlap 20 --screen_interval 10 \
#--read_length 300 --FW_primer_len 17 --RV_primer_len 21 -o results/

#Optional algorithm (when both -f and -r are provided):

#python script.py --marker_size_min 250 --minimum_overlap 20 --screen_interval 10 \
#--read_length 300 --FW_primer_len 17 --RV_primer_len 21 \
#-f 100:10:200 -r 100,150,200 -o results/

###################################

def parse_args():
    parser = argparse.ArgumentParser(
        description="Generate trimming parameter combinations based on user input."
    )

    # Required arguments (for mandatory algorithm)
    parser.add_argument("--marker_size_min", type=int, required=True,
                        help="Minimum marker size.")
    parser.add_argument("--minimum_overlap", type=int, 
                        help="Minimum required overlap.")
    parser.add_argument("--screen_interval", type=int, required=True,
                        help="Difference between two consecutive values of a trimming parameter.")
    parser.add_argument("--read_length", type=int, required=True,
                        help="Maximum read length.")
    parser.add_argument("--FW_primer_len", type=int, required=True,
                        help="Forward primer length.")
    parser.add_argument("--RV_primer_len", type=int, required=True,
                        help="Reverse primer length.")
    parser.add_argument("--outdir", "-o", type=str, required=True,
                        help="Output directory.")

    # Optional arguments 
    parser.add_argument("--trunclenf_range", "-f", type=str,
                        help="Format: 'min:interval:max', 'value1,value2', or 'value'.")
    parser.add_argument("--trunclenr_range", "-r", type=str,
                        help="Format: 'min:interval:max', 'value1,value2', or 'value'.")
    parser.add_argument("--skip_trim_screening", action="store_true",
                    help="Skip screening: write a single run with --trunclenf and --trunclenr, "
                         "or a 'no_trimming' run (trunclenf=0, trunclenr=0) if they are not given or both 0.")
    parser.add_argument("--trunclenf", type=int, default=0,
                        help="Forward trimming length, only used with --skip_trim_screening. 0 for no trimming.")
    parser.add_argument("--trunclenr", type=int, default=0,
                        help="Reverse trimming length, only used with --skip_trim_screening. 0 for no trimming.")

    return parser.parse_args()

def parse_range(value):
    """Parse range input in the format min:interval:max or comma-separated values."""
    if ':' in value:  # Range format
        try:
            start, interval, end = map(int, value.split(':'))
            return [start + i * interval for i in range((end - start) // interval + 1)]
        except ValueError:
            raise ValueError(f"Invalid range format: {value}")
    elif ',' in value:  # Comma-separated
        return [int(v.strip()) for v in value.split(',')]
    else:  # Single value
        return [int(value)]

def run_optional_algorithm(trunclenf_range, trunclenr_range, outdir):
    f_values = parse_range(trunclenf_range)
    r_values = parse_range(trunclenr_range)
    combinations = list(itertools.product(f_values, r_values))
    run_data = [{"run": f"run_{f:03d}{r:03d}", "trunclenf": f, "trunclenr": r, "run_type": "screened"} for f, r in combinations]

    os.makedirs(outdir, exist_ok=True)
    output_path = os.path.join(outdir, "summary_params_settings.csv")
    pd.DataFrame(run_data).to_csv(output_path, index=False)

def run_mandatory_algorithm(args):
    total_min = args.marker_size_min + args.minimum_overlap + 10 # allow 10bp buffer for min_marker_size
    min_val = 50 # consistent with dada2
    max_val = args.read_length
    interval = args.screen_interval
    f_len = args.FW_primer_len
    r_len = args.RV_primer_len

    f_values = [x for x in (np.arange(min_val, max_val + 1, interval) - f_len) if x >= min_val]
    r_values = [x for x in (np.arange(min_val, max_val + 1, interval) - r_len) if x >= min_val]

    valid_combinations = [
        (f, r) for f, r in itertools.product(f_values, r_values)
        if f + r >= total_min
    ]

    if not valid_combinations:
        sys.exit(
            f"ERROR: No trimming lengths to screen. With a read length of {max_val}, forward and reverse reads "
            f"cannot reach the {total_min} bases needed to overlap (marker_size_min + minimum_overlap + 10). "
            "Check --marker_size_min, or decrease --minimum_overlap or --screen_interval."
        )

    run_data = [{"run": f"run_{f:03d}{r:03d}", "trunclenf": f, "trunclenr": r, "run_type": "screened"} for f, r in valid_combinations]

    os.makedirs(args.outdir, exist_ok=True)
    output_path = os.path.join(args.outdir, "summary_params_settings.csv")
    pd.DataFrame(run_data).to_csv(output_path, index=False)

def run_fixed_lengths(trunclenf, trunclenr, outdir):
    os.makedirs(outdir, exist_ok=True)
    output_path = os.path.join(outdir, "summary_params_settings.csv")
    pd.DataFrame([{
        "run": f"run_{trunclenf:03d}{trunclenr:03d}",
        "trunclenf": trunclenf,
        "trunclenr": trunclenr,
        "run_type": "fixed",
    }]).to_csv(output_path, index=False)

def run_no_trimming(outdir):
    os.makedirs(outdir, exist_ok=True)
    output_path = os.path.join(outdir, "summary_params_settings.csv")
    pd.DataFrame([{
        "run": "run_no_trimming",
        "trunclenf": 0,
        "trunclenr": 0,
        "run_type": "no_trimming",
    }]).to_csv(output_path, index=False)


def main():
    args = parse_args()

    if args.skip_trim_screening and (args.trunclenf or args.trunclenr):
        run_fixed_lengths(args.trunclenf, args.trunclenr, args.outdir)
    elif args.skip_trim_screening:
        run_no_trimming(args.outdir)
    elif args.trunclenf_range and args.trunclenr_range:
        run_optional_algorithm(args.trunclenf_range, args.trunclenr_range, args.outdir)
    else:
        run_mandatory_algorithm(args)








if __name__ == "__main__":
    sys.exit(main())

