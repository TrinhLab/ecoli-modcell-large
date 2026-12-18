# Plots most used module reactions by product. Only considers compatible designs.
# Prints to stdout the list of reactions that appear in the resulting figure
# todo: Test module occurrence when beta > 1 (expect that reacions will be grouped)

import argparse
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
#import matplotlib as rc
import numpy as np
#import squarify # This is my fork that allows padding
from general import setup_plot_look, get_prod_id2name


def main():
    parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('pf_path', help='Path to modcell output pareto front .csv input file')
    parser.add_argument('-t','--threshold', help='Compatibility threshold', default=0.5, type=float)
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

    #if args.pf_path[-5] != "1":
        #raise ValueError('Behaviour with beta >1 untested')

    if args.output == default_output:
        args.output = "{}_comp_{}_module_usage.svg".format(args.pf_path[:-4], str(args.threshold).replace('.', 'p'))

    # Determine module usage
    df = pd.read_csv(args.pf_path)
    # print(df)
    rxns = []
    usage = {}
    for colname in df.columns[df.columns.str.contains("module")]:
        comp_idx = df[colname.replace('module', 'objective')] >= args.threshold
        tdf = df.loc[comp_idx, colname]
        # print(tdf)
        
        # Handle multiple reactions per module
        expanded = []
        for val in tdf.dropna():
            if isinstance(val, str) and (val.startswith('[') or ',' in val):
                # Parse list or comma-separated string
                try:
                    import ast
                    parsed = ast.literal_eval(val) if val.startswith('[') else val.split(',')
                    expanded.extend([str(v).strip() for v in (parsed if isinstance(parsed, list) else [parsed])])
                except:
                    expanded.append(val)
            else:
                expanded.append(str(val))
        
        ocs = pd.Series(expanded).value_counts()/comp_idx.sum() if expanded else pd.Series(dtype=float)
        if not ocs.empty:
            sizes = ocs.values.tolist()
            sizes.append(1-sum(ocs.values))
            sizes = [100*s for s in sizes]
            names = ocs.index.tolist()
            rxns.extend(names)
            names.append('None')
            usage[colname] = dict(zip(names, sizes))
    
    udf = pd.DataFrame(usage)
    udf.fillna(value=0, inplace=True)
    # print(udf)
    colors = assign_colors(udf)

    # Plot time
    setup_plot_look(args)

    barWidth = 0.7

    names = [colid.replace('(module)', '') for colid in udf.columns]
    prod_id2name = get_prod_id2name(args)
    if prod_id2name:
        names = [prod_id2name[n] for n in names]

    r = [_ for _ in range(0,len(names))] #[0,1,2,3,4]

    color_idx = 0
    left = [0 for _ in range(0,len(names))]
    for index, row in udf.iterrows():
        plt.barh(r, row.tolist(), left=left, color=colors[color_idx], edgecolor='white', height=barWidth, label=index)
        left = [l + val for l, val in zip(left, row.tolist())]
        color_idx += 1

    plt.yticks(r, names)
    plt.ylabel("Module reaction")

    plt.xlabel("Module usage in compatible designs (%)")
    plt.legend(loc='upper left', bbox_to_anchor=(1,1), ncol=1)

    plt.tight_layout()
    plt.savefig(args.output, dpi=300)

    unique_rxns = list(set(rxns))
    print(f"Number of unique module reactions: {len(unique_rxns)}")
    [print(rxn) for rxn in unique_rxns]


def assign_colors(udf):
    # Generate enough colors for all reactions
    n_colors_needed = len(udf)
    
    # Start with base colors
    colors = ["#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd","#8c564b",
           "#e377c2","#7f7f7f","#bcbd22","#17becf","#aec7e8","#ffbb78",
           "#98df8a","#ff9896","#c5b0d5","#c49c94","#f7b6d2","#c7c7c7",
           "#dbdb8d","#9edae5","#393b79","#5254a3","#6b6ecf","#9c9ede","#637939"]
    
    # If we need more colors, generate them from color palettes
    if n_colors_needed > len(colors):
        # Add more colors from seaborn palettes
        additional_colors = []
        palettes = ['Set2', 'Set3', 'Pastel1', 'Pastel2', 'Dark2', 'tab20', 'tab20b', 'tab20c']
        for palette in palettes:
            try:
                additional_colors.extend([f"#{int(r*255):02x}{int(g*255):02x}{int(b*255):02x}" 
                                        for r, g, b in sns.color_palette(palette)])
                if len(colors) + len(additional_colors) >= n_colors_needed:
                    break
            except:
                pass
        colors.extend(additional_colors)
    
    # Ensure we have enough colors
    colors = colors[:n_colors_needed]
    
    # Assign gray to None and swap
    if 'None' in udf.index:
        none_idx = udf.index.get_loc('None')
        if none_idx < len(colors):
            gray = '#7f7f7f'
            if 7 < len(colors):
                rep_color = colors[none_idx]
                colors[none_idx] = gray
                if colors[7] != gray:  # Don't swap if position 7 is already gray
                    colors[7] = rep_color
            else:
                colors[none_idx] = gray
    
    return colors


if __name__ == '__main__':
   main()


