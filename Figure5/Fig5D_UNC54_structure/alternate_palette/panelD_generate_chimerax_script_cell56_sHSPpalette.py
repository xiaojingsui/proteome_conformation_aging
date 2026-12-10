# Variant of the generate_chimerax_script cell of
# ../20250604_myosin_ts_ResidueDepth_ChimeraX_UNC54_surface_color.ipynb
# Changes: ribbon colour, PK-site sphere colour by direction, output PNG name suffix.
import matplotlib.cm as cm
import matplotlib.colors as mcolors

import os
import numpy as np
import subprocess
import shlex
from pathlib import Path
from IPython.display import Image, display
from tqdm import tqdm

def generate_chimerax_script(uniprot, pdb_filepath, match_df, fig_dirpath, genesymbol, column_name, df_name):
    """
    Generate a ChimeraX script to visualize peptide data on a PDB structure.
    """
    script_lines = [
        f'open "{pdb_filepath}"',
        'setattr g display false',
        'cartoon',

        #'color paleturquoise',
#'color cornflowerblue',
'color #C8C8C8',  # neutral ribbon (was steelblue) so the blue PK sites stay visible
'transparency 0.1 cartoon',
        'hide atoms',
        #'transparency 85 models',
         'surface probeRadius 5.0',
'color white surface', 
         'transparency /A 70',

    ]

    # Define color mapping for peptide types and signs
    #color_map = {
        #('half', 1): 'cyan',   # Positive half
        #('half', -1): 'pink',  # Negative half
        #('full', 1): 'red',    # Positive full
        #('full', -1): 'blue'   # Negative full
    #}
    
    # Create a custom red-to-blue colormap with a smooth gradient
    #colors = ["red", "white", "blue"]  # Red -> White -> Blue
    #cmap = mcolors.LinearSegmentedColormap.from_list("RedBlue", colors)

    cmap = plt.get_cmap("bwr")
    
    # Normalize the values in column_name to the range [0, 1]
    norm = mcolors.Normalize(vmin=-1.5, vmax=1.5)
    
    for _, d in match_df.iterrows():

        # Get the normalized value
        norm_value = norm(d[column_name])
        
        # Get the color from the custom colormap
        color = mcolors.to_hex(cmap(norm_value))
        
        # Always calculate sel_str and color_choice
       #sel_str = f'/A:{int(d["adjusted_startposition"])}-{int(d["endposition"])}'
        #color_choice = color_map.get((d['peptidetype'], int(d['sign'])), 'white')
        
        # Add commands for sel_str and color_choice
        #script_lines.append(f'color {sel_str} {color}')
        
        # Skip residue-specific commands if residue is NaN
        if pd.isna(d['residue']):
            continue  # Skip this iteration
        
        # Process residue-specific commands
        residue = d['residue']
        depth = d['avg_depth']
        label_text = f"{depth:.2f} Å"
        
        
        # sHSP palette: more PK-accessible = #00AEEF (blue), less PK-accessible = #7B3294 (purple)
        # column_name holds PK accessibility (fully tryptic values already sign-flipped in cell 1)
        color_set = '#00AEEF' if d[column_name] > 0 else '#7B3294'
        # Add residue-specific commands to the script
        script_lines.append(f'show :{int(residue)}')
        script_lines.append(f'style :{int(residue)} sphere')
        #script_lines.append(f'label :{int(residue)} text "{label_text}" height 7.0 color black')
        script_lines.append(f'color /A:{int(residue)} {color_set}')
        
    script_lines.extend([
        'view',
         'turn x 105',
        'turn y -30',
        'turn z -80',
        f'save "{os.path.join(fig_dirpath, f"chimerax_{uniprot}_{genesymbol}_{df_name}_residue_depth_sHSPpalette.png")}" format png width 4000 height 3000 transparentBackground true',
        #f'save "{os.path.join(fig_dirpath, f"chimerax_{uniprot}_{genesymbol}_{df_name}_residue_depth.png")}" format png width 400 height 300 transparentBackground true',
        
        'exit'
    ])
    
    script_path = os.path.join(fig_dirpath, f'chimerax_script_{uniprot}_{df_name}_residue_depths.cxc')
  
    with open(script_path, 'w') as f:
        f.write('\n'.join(script_lines))
    
    return script_path




# Dictionary to map DataFrame objects to their variable names
df_name_map = {id(df): name for name, df in globals().items() if isinstance(df, pd.DataFrame) and id(df) in [id(d) for d in dfs]}

for i in range(len(dfs)):
    df = dfs[i]
    df_name = df_name_map.get(id(df), f'dfs[{i}]')  # Get the variable name or default to dfs[i]
    print(f'Processing DataFrame: {df_name}')  # Print the actual variable name
    uniprots_2 = [#'P55155', 'P05690', 'Q9N4J2', 'P18947', 'P06125', 'P18948', 'P34383', 'P02513', 'V6CLQ2',,'G5EG62'
                  'P02566']
    fig_dirpath = fig_dir[i]
    column_name = column_list[i]

    for uniprot in tqdm(uniprots_2, desc="Processing UniProt IDs"):
        pdb_filepath = pdb_dirpath / f'AF-{uniprot}-F1-model_v4.pdb'
        print(f'Checking PDB file: {pdb_filepath}')
        print(f'Exists? {os.path.exists(pdb_filepath)}')

        if os.path.exists(pdb_filepath):
            columns = [ 'genesymbol_clean','uniprot_id','peptidesequence', 'residue',column_name,'peptidetype','avg_depth','adjusted_startposition', 'endposition', ]
            
            
            match = df['uniprot_id'] == uniprot
            print(f'There are {sum(match)} sequences for {uniprot}')
            
            if sum(match) == 0:
                print(f'No data found for UniProt ID: {uniprot}')
                continue
            
            # Get the genesymbol_clean value if it exists
            genesymbol_values = df[df['uniprot_id'] == uniprot]['genesymbol_clean'].values
            if len(genesymbol_values) > 0:
                genesymbol = genesymbol_values[0]
                print(f'Gene symbol: {genesymbol}')
            else:
                print(f'No gene symbol found for UniProt ID: {uniprot}')
                genesymbol = 'unknown'  # Assign a default value or skip
            
            match_df = df[df['uniprot_id'] == uniprot][columns]
            match_df.insert(0, 'sign', np.sign(match_df[f'corrected_avg_log2_fc_comparedby{compared_col[i]}_pk{sample_col[i]}']))
            
            peptidetype_counts = match_df.groupby(['peptidetype', 'sign']).size().unstack(fill_value=0)
            for peptidetype in peptidetype_counts.index:
                print(f'{peptidetype} - Positive: {peptidetype_counts.loc[peptidetype, 1] if 1 in peptidetype_counts.columns else 0}')
                print(f'{peptidetype} - Negative: {peptidetype_counts.loc[peptidetype, -1] if -1 in peptidetype_counts.columns else 0}')

            # Sort the DataFrame by 'startposition' in ascending order
            match_df_sorted = match_df.sort_values(by='adjusted_startposition')
            
            # Print peptide sequence, peptide type, and corrected_avg_log2_fc value
            for _, row in match_df_sorted.iterrows():
                print(f" {row['peptidesequence']}, "
                    f"{int(row['adjusted_startposition'])}-{int(row['endposition'])}, "
                      f"{row['peptidetype']}, "
                      f"{row[f'corrected_avg_log2_fc_comparedby{compared_col[i]}_pk{sample_col[i]}']}")
                
            assert sum(match) > 0, 'No segments found!'
            
            script_path = generate_chimerax_script(uniprot, pdb_filepath, match_df, fig_dirpath, genesymbol, column_name, df_name)
            chimerax_executable = '/Applications/ChimeraX-1.8.app/Contents/MacOS/ChimeraX'  # path to the ChimeraX executable
            
            # Use shlex.quote to properly handle paths with spaces
            script_path_quoted = shlex.quote(script_path)
            
            # Run ChimeraX with the script
            subprocess.run([chimerax_executable, '--script', script_path_quoted])

            # Display the saved image in the Jupyter Notebook
            image_path = os.path.join(fig_dirpath, f"chimerax_{uniprot}_{genesymbol}_{df_name}_residue_depth.png")
            if os.path.exists(image_path):
                display(Image(filename=image_path))
            else:
                print(f"Image not found: {image_path}")
