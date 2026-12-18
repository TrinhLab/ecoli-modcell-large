import cobra
import pandas as pd
import os
import numpy as np
import argparse



def main():
    parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('pf_path', help='Path to modcell output pareto front .csv input file')
    parser.add_argument('-t','--threshold', help='Compatibility threshold', default=0.6, type=float)
    parser.add_argument('-i2n','--id2name_path', help='Path to modcell output pareto front .csv input file', default=None)
    parser.add_argument('-sid','--solution_id', help='suffix for output file name', default='pf', type=str)
    #  Defaults
    default_output = "module_<pf>_comp_<threshold>.svg"
    parser.add_argument('-o','--output', help='output file name', default=default_output, type=str)
    parser.add_argument('-f','--font', help='Font name', default='Arial', type=str)
    parser.add_argument('-fs','--font_size', help='Font size', default=12, type=int)
    parser.add_argument('-w','--width', help='Figure dimensions (inches)', default=5, type=float)
    parser.add_argument('-x','--height', help='Figure dimensions (inches)', default=6, type=float)

    args = parser.parse_args()

    pass

if __name__ == '__main__':
    main()