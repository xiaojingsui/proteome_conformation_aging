"""
sui_pk_preamble.py
Shared data-processing preamble for the Fig 2 structure-painting pipeline.
Extracted verbatim (cells 0-23) from
  20260626_polyQ_aging_Python_pel_wt_d9_impute_Limma_D169-PK_HSP90_structure.ipynb
(the same cells are byte-identical in the TRiC / proteasome / ribosome notebooks of 2026-06-26).
Only three edits: display() -> _display() no-op, export() calls to for_limma/ disabled,
and data_folder resolves either spelling of the data path.
Running this file yields `df_final`: limma-corrected PK peptide table merged with protein layers.
"""
def _display(*a, **k):
    pass

import os, glob
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA
from pathlib import Path
from scipy.stats import ttest_ind, ttest_1samp
from matplotlib_venn import venn2, venn2_circles,venn3, venn3_circles
import re

from statsmodels.stats.multitest import multipletests

sns.set(font_scale = 1)
sns.set_style('white')
sns.set_palette('muted')
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['font.family'] = 'Arial'

# %% ---- notebook cell ----
#define useful functions

#remove E.coli, contaminants & reverse hits
def protein_id_cleanup(df, change_col):
    not_include = ['ECO57','contaminant','##']
    not_include_pattern = '|'.join(not_include)
    df_clean = df.loc[~(df[change_col].str.contains(not_include_pattern, case=False))]
    
    return df_clean

#change column names to their true names and change all column names to lower case
#change column names to their true names and change all column names to lower case
def change_col_name(df, replace_str):
    df.columns = df.columns.str.replace(replace_str,'',regex=True)
    true_col_name = {}
    for col in df.columns:
        position = -2
        temp = list(col)
        if col[-2]=='A':
            temp[position]='wt_d1_r'
            true_col_name[col]=''.join(temp) #rename the A to true name
        if col[-2]=='B':
            temp[position]='wt_d6_r'
            true_col_name[col]=''.join(temp)
        if col[-2]=='C':
            temp[position]='wt_d9_r'
            true_col_name[col]=''.join(temp)
        if col[-2]=='D':
            temp[position]='polyq_d1_r'
            true_col_name[col]=''.join(temp)
        if col[-2]=='E':
            temp[position]='polyq_d6_r'
            true_col_name[col]=''.join(temp)
        if col[-2]=='F':
            temp[position]='polyq_d9_r'
            true_col_name[col]=''.join(temp)
    df_true_name = df.rename(columns=true_col_name)
    df_true_name.columns = df_true_name.columns.str.lower() #change all column names to lower case
    
    return df_true_name

#Annotate peptides with full or half-tryptic peptides
def annotate_peptide(df):
    df['peptidetype']= np.where(df['peptidesequence'].str.match(pat ='[RK]\.[A-Z]*\**[A-Z]*[KR]\.[A-Z]*|[RK]\.[A-Z]*\**[A-Z]*\.[\-]|[\-].[A-Z]*\**[A-Z]*[KR]\.[A-Z]*'), True, False).astype(str) 
    df.replace(to_replace='True',value='full',inplace=True)
    df.replace(to_replace='False',value='half',inplace = True) 
    
    return df

#calculate various raw ratios of WCL, SOL, PEL, TO, PK (only compatible with one-sample-ttest)
#Convert fully-tryptic peptide ratios from PK samples to '-' to be consistent with half-tryptic peptides
#Adding polyQ_d6/WT_d6, poly_d9/WT_d9
def ratio_calculation(df,fraction_type=['pk','to','sol','pel','wcl'],
    compared_cols = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6'],
    sample_types =['_','_wt_d9','_polyq','_polyq_d9']):
    
    for fraction in fraction_type:
        cols_remove0values = df.columns[pd.Series(df.columns).str.startswith(fraction+'_')]
        #print(cols_remove0values)
        df[cols_remove0values]=df[cols_remove0values].replace(0,np.nan)
        #print(df[cols_remove0values])
        for i in range(0,len(compared_cols)):
            #print(fraction+compared_cols[i])
            #print(pd.Series(df.columns).str.startswith(fraction+compared_cols[i]))
            df_avg = df[df.columns[pd.Series(df.columns).str.startswith(fraction+compared_cols[i])]].mean(axis=1)
            #print(df_avg)
            for sample in sample_types[i]:                
                cols = df.columns[pd.Series(df.columns).str.startswith(fraction+sample)]
                #print(fraction+sample)
                df[cols]=df[cols].replace(0,np.nan) #replace all 0 values to nan.
                for col in cols:
                    #print(col)
                    df['log2_fc_comparedby'+compared_cols[i]+'_'+col] = np.log2(df[col]/df_avg)
                    
    return df

#Calculate the p-values using one-sample t-test
#First calculate the p-value for WCL and TO (as these are those to be normalized to)

def one_sample_ttest_fc(df):
    fraction_type=['to','wcl']
    compared_cols = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6']
    sample_types = [
        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
        ['_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_polyq_d9']#see above
    ]

    for fraction in fraction_type:
        for i in range(0,len(compared_cols)):
            for sample in sample_types[i]:
                sample_cols = df.columns[
                    pd.Series(df.columns).str.startswith('log2_fc_comparedby'+compared_cols[i]+'_'+fraction+sample)]
                df['p-val_comparedby'+compared_cols[i]+'_'+fraction+sample]=ttest_1samp(
                    df[sample_cols],nan_policy='omit',axis=1,popmean=0)[1]

    return df


#Caculate the corrected ratios of TO, SOL, PEL (to WCL), PK (to TO)
#####As each sample is paired bwtween SOL, PEL, TO and WCL, they will be corrected in a paired way
### For PK sample, fully-tryptic peptides were converted to '-' to be consistent with half-tryptic peptides

def corrected_ratio_based_all_protein(df,fraction_type=['wcl','to','sol','pel','pk']):
    
    compared_cols = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6']
    sample_types = [
        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
        ['_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_polyq_d9']#see above
    ]
    for fraction in fraction_type:
        if fraction =='wcl':
            for i in range(0,len(compared_cols)):
                sample_cols = df.columns[pd.Series(df.columns).str.startswith(
                    'log2_fc_comparedby'+compared_cols[i]+'_'+fraction)]          
                for col in sample_cols:
                    df['corrected_'+col]= df[col] # note no correction for wcl
        elif fraction == 'pk':
            for i in range(0,len(compared_cols)):
                sample_cols = df.columns[pd.Series(df.columns).str.startswith(
                    'log2_fc_comparedby'+compared_cols[i]+'_'+fraction)] 
                for col in sample_cols:
                    df['corrected_'+col]= np.where(
                        df['peptidetype']=='half',(df[col]-df[col.replace(fraction, 'to')]),-(df[col]-df[col.replace(fraction, 'to')])
                    )
                        
        else: # for'to','sol','pel'
            for i in range(0,len(compared_cols)):
                sample_cols = df.columns[pd.Series(df.columns).str.startswith(
                    'log2_fc_comparedby'+compared_cols[i]+'_'+fraction)] 
                for col in sample_cols:
                    df['corrected_'+col]= df[col]-df[col.replace(fraction, 'wcl')]
    return df

#Caculate the corrected ratios to wt_d1_avg of SOL, PEL (to WCL), PK (to TO)
#####As each sample is paired bwtween SOL, PEL, TO and WCL, they will be corrected in a paired way
######This code is for only corrected for those p-val<=0.05 (significantly changed proteins)
#### for PK samples, fully-tryptic peptides were converted to '-' to be consistent with half-tryptic peptides

def corrected_ratio_based_sig_protein(df,fraction_type=['wcl','to','sol','pel','pk'],
    compared_cols = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6'],
    sample_types = [
        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
        ['_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_polyq_d9']#see above
    ]):
    for fraction in fraction_type:
        if fraction =='wcl':
            for i in range(0,len(compared_cols)):
                sample_cols = df.columns[pd.Series(df.columns).str.startswith(
                    'log2_fc_comparedby'+compared_cols[i]+'_'+fraction)]            
                for col in sample_cols:
                    df['corrected_'+col]= df[col] # note no correction for wcl
        elif fraction=='pk':
             for i in range(0,len(compared_cols)):
                sample_cols = df.columns[pd.Series(df.columns).str.startswith(
                    'log2_fc_comparedby'+compared_cols[i]+'_'+fraction)]  
                for col in sample_cols:
                    col_1 = col.replace('log2_fc','adj_p-val')
                    col_2 = col_1.replace(fraction,'to')
                    size= len(col_2)
                    col_3 = col_2[:size-3]
                    df['conversion_'+col]= (df[col]-df[col.replace(fraction, 'to')]).where(df[col_3]<=0.05,other=df[col])
                    df['corrected_'+col]= np.where(
                    df['peptidetype']=='half',df['conversion_'+col],df['conversion_'+col]) #No converision
        else:
            for i in range(0,len(compared_cols)):
                sample_cols = df.columns[pd.Series(df.columns).str.startswith(
                    'log2_fc_comparedby'+compared_cols[i]+'_'+fraction)]  
                for col in sample_cols:
                    col_1 = col.replace('log2_fc','adj_p-val')
                    col_2 = col_1.replace(fraction,'wcl')
                    size= len(col_2)
                    col_3 = col_2[:size-3]
                    df['corrected_'+col]= (df[col]-df[col.replace(fraction, 'wcl')]).where(df[col_3]<=0.05,other=df[col])
    return df

#Second calculate the p-value for SOL, PEL, TO, PK (as these are those to be normalized to)

def one_sample_ttest_corrfc(df):
    fraction_type=['sol','pel','to','pk','wcl']
    compared_cols = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6']
    sample_types = [
        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
        ['_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_polyq_d9']#see above
    ]

    for fraction in fraction_type:
        for i in range(0,len(compared_cols)):
            for sample in sample_types[i]:
                sample_cols = df.columns[
                    pd.Series(df.columns).str.startswith('corrected_log2_fc_comparedby'+compared_cols[i]+'_'+fraction+sample)]
                df['corrected_p-val_comparedby'+compared_cols[i]+'_'+fraction+sample]=ttest_1samp(
                    df[sample_cols],nan_policy='omit',axis=1,popmean=0)[1]

    return df


# calculate the avg of corrected PK, SOL, PEl, TO and WCL (acturally fc)
def avg(df,fraction_type=['sol','pel','to','pk','wcl'],
    compared_cols = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6'],
    sample_types = [
        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
        ['_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_polyq_d9']#see above
    ]):

    for fraction in fraction_type:
        for i in range(0,len(compared_cols)):
            for sample in sample_types[i]:
                sample_cols = df.columns[
                    pd.Series(df.columns).str.startswith('corrected_log2_fc_comparedby'+compared_cols[i]+'_'+fraction+sample)]
                df['corrected_avg_log2_fc_comparedby'+compared_cols[i]+'_'+fraction+sample]=df[sample_cols].mean(axis=1)

    return df

#Select the dataframe based on p-val and fold-change (p<0.05 and fold-change can be changed), 
#and return the peptides dataframe.
def peptide_sele_sig_fc(df,pval_thres=0.05,fc_thres_protein=2,
                        fraction_type=['sol','pel','to','pk','wcl'],
                        compared_cols = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6'],
                        sample_types = [
                                        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
                                        ['_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_polyq_d9']#see above
                                    ],groupby_index='peptidesequence',
                        fc_thres_pk=2,peptide_filter=0,peptide_type=['full','half']):
    df_sig_fc=[]
    for fraction in fraction_type:
        if fraction=='pk':
            for i in range(0,len(compared_cols)):
                for sample in sample_types[i]:
                    df_sig = df[
                        (df['adj_p-val_comparedby'+compared_cols[i]+'_'+fraction+sample] <=pval_thres)&
                        (df[fraction+' peptides'] > peptide_filter)&
                        (df['peptidetype'].isin(peptide_type))&
                        ((df['corrected_avg_log2_fc_comparedby'+compared_cols[i]+'_'+fraction+sample] >= np.log2(fc_thres_pk))|
                        (df['corrected_avg_log2_fc_comparedby'+compared_cols[i]+'_'+fraction+sample] <= -np.log2(fc_thres_pk)))
                    ]
                df_sig_fc.append(df_sig)
        else:
            for i in range(0,len(compared_cols)):
                for sample in sample_types[i]:
                    df_sig = df[
                        (df['adj_p-val_comparedby'+compared_cols[i]+'_'+fraction+sample] <=pval_thres)&
                        (df[fraction+' peptides'] > peptide_filter)&
                        (df['peptidetype'].isin(peptide_type))&
                        ((df['corrected_avg_log2_fc_comparedby'+compared_cols[i]+'_'+fraction+sample] >= np.log2(fc_thres_protein))|
                        (df['corrected_avg_log2_fc_comparedby'+compared_cols[i]+'_'+fraction+sample] <= -np.log2(fc_thres_protein)))
                    ]
                df_sig_fc.append(df_sig)    
    df_sig_fc=pd.concat(df_sig_fc)
    df_sig_fc_peptide=df_sig_fc.groupby(groupby_index).first()#Remove duplicates
    
    print('The number of significanlty changed peptides is:' + str(df_sig_fc_peptide.shape[0]))
    return df_sig_fc_peptide

#Select the dataframe based on p-val and fold-change (p<0.05 and fold-change can be chagned), 
#and return the protein dataframe.

def protein_sele_sig_fc(df,pval_thres=0.05,fc_thres_protein=2,
                        fraction_type=['sol','pel','to','pk','wcl'],
                        compared_cols = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6'],
                        sample_types = [
                                        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
                                        ['_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_polyq_d9']#see above
                                    ],groupby_index='genesymbol_clean',p_type='adj_',
                        fc_thres_pk=2,peptide_filter=0,peptide_type=['full','half']):
    df_sig_fc=[]
    for fraction in fraction_type:
        if fraction=='pk':
            for i in range(0,len(compared_cols)):
                for sample in sample_types[i]:
                    df_sig = df[
                        (df[p_type+'p-val_comparedby'+compared_cols[i]+'_'+fraction+sample] <=pval_thres)&
                        (df[fraction+' peptides'] > peptide_filter)&
                        (df['peptidetype'].isin(peptide_type))&
                        ((df['corrected_avg_log2_fc_comparedby'+compared_cols[i]+'_'+fraction+sample] >= np.log2(fc_thres_pk))|
                        (df['corrected_avg_log2_fc_comparedby'+compared_cols[i]+'_'+fraction+sample] <= -np.log2(fc_thres_pk)))
                    ]
                df_sig_fc.append(df_sig)
        else:
            for i in range(0,len(compared_cols)):
                for sample in sample_types[i]:
                    df_sig = df[
                        (df[p_type+'p-val_comparedby'+compared_cols[i]+'_'+fraction+sample] <=pval_thres)&
                        (df[fraction+' peptides'] > peptide_filter)&
                        ((df['corrected_avg_log2_fc_comparedby'+compared_cols[i]+'_'+fraction+sample] >= np.log2(fc_thres_protein))|
                        (df['corrected_avg_log2_fc_comparedby'+compared_cols[i]+'_'+fraction+sample] <= -np.log2(fc_thres_protein)))
                    ]
                df_sig_fc.append(df_sig)
                #print(df_sig_fc)
    df_sig_fc=pd.concat(df_sig_fc)
    df_sig_fc_protein=df_sig_fc.groupby(groupby_index).first()#
    print('The number of significanlty changed proteins is:' + str(df_sig_fc_protein.shape[0]))
    return df_sig_fc_protein


#this col_fo_visualisation shows the same order of fraction_type.
def col_for_visualisation_clustermap(df, nan_policy=False,fraction_type=['sol','pel','to','pk','wcl'],
                          compared_cols = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6'],
                          sample_types = [
                                        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
                                        ['_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_polyq_d9']#see above
                                    ]):
    sele_cols_vis=[]
    if nan_policy == True:
        for fraction in fraction_type:
            for i in range(0,len(compared_cols)):
                for sample in sample_types[i]:
                    sele_cols='corrected_avg_log2_fc_comparedby'+compared_cols[i]+'_'+fraction+sample
                    sele_cols_vis.append(sele_cols)
        df_out= df[sele_cols_vis].fillna(0)#filling NaN values with 0
    else:
        for fraction in fraction_type:
            for i in range(0,len(compared_cols)):
                for sample in sample_types[i]:
                    sele_cols='corrected_avg_log2_fc_comparedby'+compared_cols[i]+'_'+fraction+sample
                    sele_cols_vis.append(sele_cols)
        df_out= df[sele_cols_vis].dropna(how='any')#filling NaN values with 0
    return df_out

#Generate clustermap of my own choice
def clustermap_mychoice(df,fc_thres_protein=2,fc_thres_pk=2,col_cluster=True,row_cluster=True,
                fraction_type_sig=['sol','pel','to','pk','wcl'],
                     fraction_type_vis=['sol','pel','to','pk','wcl'],
                     peptide_filter=0,color='BrBG_r',figsize=(10,10),
                         compared_cols_sig = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6'],
                          sample_types_sig = [
                                        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
                                        ['_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_polyq_d9']#see above
                                    ],
                        compared_cols_vis = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6'],
                          sample_types_vis = [
                                        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
                                        ['_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_polyq_d9']#see above
                                    ],
                     peptide_type=['half','full']):
    df_sig = protein_sele_sig_fc(df,pval_thres=0.05,fc_thres_protein=fc_thres_protein,
                                   fc_thres_pk=fc_thres_pk,fraction_type=fraction_type_sig,
                                   peptide_filter=peptide_filter,sample_types=sample_types_sig,
                                   peptide_type=peptide_type,compared_cols =compared_cols_sig )
    df_vis =col_for_visualisation_clustermap(df_sig, fraction_type=fraction_type_vis,
                                           compared_cols =compared_cols_vis,
                                           sample_types=sample_types_vis)
    ##plot the figures for visualization
    fig= sns.clustermap(df_vis,cmap=sns.color_palette(color,1001),figsize=figsize,
                        vmin=-5,vmax=5,col_cluster=col_cluster,row_cluster=row_cluster)
    return fig        
        
#Generate clustermap of my own choice
def clustermap_mychoice_peptide(df,fc_thres_protein=2,fc_thres_pk=2,col_cluster=True,row_cluster=True,
                fraction_type_sig=['sol','pel','to','pk','wcl'],
                     fraction_type_vis=['sol','pel','to','pk','wcl'],
                     peptide_filter=0,color='BrBG_r',figsize=(10,10),
                         compared_cols_sig = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6'],
                          sample_types_sig = [
                                        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
                                        ['_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_polyq_d9']#see above
                                    ],
                        compared_cols_vis = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6'],
                          sample_types_vis = [
                                        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
                                        ['_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_polyq_d9']#see above
                                    ],
                     peptide_type=['half','full']):
    df_sig = peptide_sele_sig_fc(df,pval_thres=0.05,fc_thres_protein=fc_thres_protein,
                                   fc_thres_pk=fc_thres_pk,fraction_type=fraction_type_sig,
                                   peptide_filter=peptide_filter,sample_types=sample_types_sig,
                                   peptide_type=peptide_type,compared_cols =compared_cols_sig )
    df_vis =col_for_visualisation_clustermap(df_sig, fraction_type=fraction_type_vis,
                                           compared_cols =compared_cols_vis,
                                           sample_types=sample_types_vis)
    ##plot the figures for visualization
    fig= sns.clustermap(df_vis,cmap=sns.color_palette(color,1001),figsize=figsize,
                        vmin=-5,vmax=5,col_cluster=col_cluster,row_cluster=row_cluster)
    return fig   

#Clustermap of protein groups (selection based on an external protein list)
              
def clustermap_proteingroup_byprotein(df_target,df,fc_thres_protein=2,fc_thres_pk=2,col_cluster=True,row_cluster=True,
                            target_merge_name='gene name',host_merge_name='genesymbol2',
                     fraction_type_sig=['sol','pel','to','pk','wcl'],
                     fraction_type_vis=['sol','pel','to','pk','wcl'],
                     peptide_filter=0,color='BrBG_r',figsize=(10,10),
                         compared_cols_sig = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6'],
                          sample_types_sig = [
                                        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
                                        ['_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_polyq_d9']#see above
                                    ],
                        compared_cols_vis = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6'],
                          sample_types_vis = [
                                        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
                                        ['_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_polyq_d9']#see above
                                    ],
                     peptide_type=['half','full']):
    sheet_names = df_target.keys()
    for sheet_name in sheet_names:
        target_list = df_target[sheet_name]
        df_target_list = df[df[host_merge_name].isin(target_list[target_merge_name])]
        
        print('The number of proteins in '+sheet_name+' is: '+ str(len(df_target_list[host_merge_name].unique())))        
        df_sig = protein_sele_sig_fc(df_target_list,pval_thres=0.05,fc_thres_protein=fc_thres_protein,
                                       fc_thres_pk=fc_thres_pk,fraction_type=fraction_type_sig,
                                       peptide_filter=peptide_filter,sample_types=sample_types_sig,
                                       peptide_type=peptide_type,compared_cols =compared_cols_sig )
        df_vis =col_for_visualisation_clustermap(df_sig, fraction_type=fraction_type_vis,
                                               compared_cols =compared_cols_vis,
                                               sample_types=sample_types_vis)
    ##plot the figures for visualization
        fig= sns.clustermap(df_vis,cmap=sns.color_palette(color,1001),figsize=figsize,
                            vmin=-5,vmax=5,col_cluster=col_cluster,row_cluster=row_cluster)
        plt.title(sheet_name)
    return fig 

def clustermap_proteingroup_bypeptide(df_target,df,fc_thres_protein=2,fc_thres_pk=2,col_cluster=True,row_cluster=True,
                            target_merge_name='gene name',host_merge_name='genesymbol2',
                     fraction_type_sig=['sol','pel','to','pk','wcl'],
                     fraction_type_vis=['sol','pel','to','pk','wcl'],
                     peptide_filter=0,color='BrBG_r',figsize=(10,10),
                         compared_cols_sig = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6'],
                          sample_types_sig = [
                                        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
                                        ['_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_polyq_d9']#see above
                                    ],
                        compared_cols_vis = ['_wt_d1','_wt_d6','_polyq_d1','_polyq_d6'],
                          sample_types_vis = [
                                        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_wt_d9'],#can be modified to add '_wt_d6' if needed
                                        ['_polyq_d1','_polyq_d6','_polyq_d9'],
                                        ['_polyq_d9']#see above
                                    ],
                     peptide_type=['half','full']):
    sheet_names = df_target.keys()
    for sheet_name in sheet_names:
        target_list = df_target[sheet_name]
        df_target_list = df[df[host_merge_name].isin(target_list[target_merge_name])]
        
        print('The number of proteins in '+sheet_name+' is: '+ str(len(df_target_list[host_merge_name].unique())))        
        df_sig = peptide_sele_sig_fc(df_target_list,pval_thres=0.05,fc_thres_protein=fc_thres_protein,
                                       fc_thres_pk=fc_thres_pk,fraction_type=fraction_type_sig,
                                       peptide_filter=peptide_filter,sample_types=sample_types_sig,
                                       peptide_type=peptide_type,compared_cols =compared_cols_sig )
        df_vis =col_for_visualisation_clustermap(df_sig, fraction_type=fraction_type_vis,
                                               compared_cols =compared_cols_vis,
                                               sample_types=sample_types_vis)
    ##plot the figures for visualization
        fig= sns.clustermap(df_vis,cmap=sns.color_palette(color,1001),figsize=figsize,
                            vmin=-5,vmax=5,col_cluster=col_cluster,row_cluster=row_cluster)
        plt.title(sheet_name)
    return fig 



# %% ---- notebook cell ----
#import protein data
_candidates = [
    Path('/Users/xiaojingsui/OneDrive - Northwestern University/Postdoc_Northwestern/Collaborate with Miguel/dec_19_21/'),
    Path('/Users/xiaojingsui/Library/CloudStorage/OneDrive-NorthwesternUniversity/Postdoc_Northwestern/Collaborate with Miguel/dec_19_21/'),
]
def _exists(p):
    try:
        return p.exists()
    except PermissionError:
        return False
data_folder = next(p for p in _candidates if _exists(p))
print('data_folder =', data_folder)

#import non_scaled
file_protein_scaled = data_folder /"Original/5TMT_analysis_Protein_Normalized_PK_semi-tryp_TO_INS_WCL_fully-tryp_scaled.tsv"

df_protein_scaled = pd.read_csv(
        file_protein_scaled, 
        sep='\t')

#remove contaminants

df_protein_scaled_remove_contaminants = protein_id_cleanup(df_protein_scaled,'Protein Id')

#change protein name
df_1 = change_col_name(df_protein_scaled_remove_contaminants,replace_str=r' scaled$')
#print(df_2)
df_1['proteinid']=df_1['protein id'] #add another proteinid column to merge with PK, to generate a whole list of proteinid


# %% ---- notebook cell ----
#remove pk proteins from proteins
remove_cols =df_1.columns[pd.Series(df_1.columns).str.startswith('pk_')]
print(remove_cols)
df_2_0 = df_1.drop(remove_cols,axis=1)

#drop pel_wt_d1_r2 & 3 as pellet_Fraction (wt_d1 seems big variations), from PCA results

remove_cols_2=[#'pel_wt_d1_r2','pel_wt_d1_r3',
               'pel_wt_d9_r2']

df_2 = df_2_0.drop(remove_cols_2,axis=1)
#impute the dropped columns with polyQ_d1_2replicates
#df_2['pel_wt_d1_r2'] = df_2['pel_polyq_d1_r2']
#df_2['pel_wt_d1_r3'] = df_2['pel_polyq_d1_r3']
#impute the dropped columns with wt_d9_avg
df_2['pel_wt_d9_r2'] = (df_2['pel_wt_d9_r1']+df_2['pel_wt_d9_r3'])/2

# %% ---- notebook cell ----
#calculate the ratios of protein

df_3=ratio_calculation(df_2,fraction_type=['to','sol','pel','wcl'],
    compared_cols = ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'],
    sample_types =[
        ['_wt_d1','_wt_d6','_wt_d9','_polyq'],
        ['_wt_d6','_wt_d9','_polyq_d6'],
        ['_wt_d9','_polyq_d9'],
        ['_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_polyq_d6','_polyq_d9']
    ])

# %% ---- notebook cell ----
list(df_3.columns)

# %% ---- notebook cell ----
#Export ratios of protein to csv to be ready for Limma analysis

def export(df,fraction_type=['_to','_wcl'],id_index='protein id',prefix='log2_fc_comparedby_'):
    for fraction in fraction_type:
        df_2 = df.set_index(id_index)
        df_3 =df_2.filter(regex=prefix+'[\w]*'+fraction+'[\w]*') 
        df_4 = df_3.sort_index(axis=1)
        file_name = 'polyq_aging'+fraction+'.csv'
        df_4.to_csv(data_folder/'pel_modify_limma_impute_wtday9_adding_polyq_aging_to_wt_d1/for_limma/'/file_name)

        
# [disabled in script] export(df_3,fraction_type=['_to','_wcl'],id_index='protein id',prefix='log2_fc_comparedby_')
# %% ---- notebook cell ----
#import Limma results

limma_wcl = pd.read_csv(
    data_folder/'pel_modify_limma_impute_wtday9_adding_polyq_aging_to_wt_d1/from_limma/polyq_aging_wcl_limma.csv',
    sep=',', 
    index_col=0 
)

# Assign the correct name to the index
limma_wcl.index.name = 'protein id'

df_limma_wcl =limma_wcl[limma_wcl.columns[
    pd.Series(limma_wcl.columns).str.startswith('P.value')]] 

print(list(df_limma_wcl.columns))
#change limma results name to be compatible with the Python version

def change_limma_name_aging(df, fraction):
    old_names = ['P.value.W6W1-W1W1', 'P.value.W9W1-W1W1', 'P.value.W9W6-W6W6', 'P.value.Q1W1-W1W1', 'P.value.Q6W1-W1W1',
                 'P.value.Q9W1-W1W1', 'P.value.Q6W6-W6W6', 'P.value.Q9W9-W9W9', 'P.value.Q6Q1-Q1Q1', 'P.value.Q9Q1-Q1Q1',
                 'P.value.Q9Q6-Q6Q6', 'P.value.(Q6Q1-Q1Q1)-(W6W1-W1W1)', 'P.value.(Q9Q1-Q1Q1)-(W9W1-W1W1)', 'P.value.adj.W6W1-W1W1', 
                 'P.value.adj.W9W1-W1W1', 'P.value.adj.W9W6-W6W6', 'P.value.adj.Q1W1-W1W1', 'P.value.adj.Q6W1-W1W1', 
                 'P.value.adj.Q9W1-W1W1', 'P.value.adj.Q6W6-W6W6', 'P.value.adj.Q9W9-W9W9', 'P.value.adj.Q6Q1-Q1Q1', 
                 'P.value.adj.Q9Q1-Q1Q1', 'P.value.adj.Q9Q6-Q6Q6', 'P.value.adj.(Q6Q1-Q1Q1)-(W6W1-W1W1)', 
                 'P.value.adj.(Q9Q1-Q1Q1)-(W9W1-W1W1)']
    new_names = ['p-val_comparedby_wt_d1_'+fraction+'_wt_d6','p-val_comparedby_wt_d1_'+fraction+'_wt_d9',
                 'p-val_comparedby_wt_d6_'+fraction+'_wt_d9','p-val_comparedby_wt_d1_'+fraction+'_polyq_d1',
                 'p-val_comparedby_wt_d1_'+fraction+'_polyq_d6','p-val_comparedby_wt_d1_'+fraction+'_polyq_d9',
                 'p-val_comparedby_wt_d6_'+fraction+'_polyq_d6','p-val_comparedby_wt_d9_'+fraction+'_polyq_d9',
                 'p-val_comparedby_polyq_d1_'+fraction+'_polyq_d6','p-val_comparedby_polyq_d1_'+fraction+'_polyq_d9',
                 'p-val_comparedby_polyq_d6_'+fraction+'_polyq_d9',
                 'p-val_comparedby_wt_d16_'+fraction+'_polyq_d16','p-val_comparedby_wt_d19_'+fraction+'_polyq_d19',
                 
                 'adj_p-val_comparedby_wt_d1_'+fraction+'_wt_d6','adj_p-val_comparedby_wt_d1_'+fraction+'_wt_d9',
                 'adj_p-val_comparedby_wt_d6_'+fraction+'_wt_d9','adj_p-val_comparedby_wt_d1_'+fraction+'_polyq_d1',
                 'adj_p-val_comparedby_wt_d1_'+fraction+'_polyq_d6','adj_p-val_comparedby_wt_d1_'+fraction+'_polyq_d9',
                 'adj_p-val_comparedby_wt_d6_'+fraction+'_polyq_d6','adj_p-val_comparedby_wt_d9_'+fraction+'_polyq_d9',
                 'adj_p-val_comparedby_polyq_d1_'+fraction+'_polyq_d6','adj_p-val_comparedby_polyq_d1_'+fraction+'_polyq_d9',
                 'adj_p-val_comparedby_polyq_d6_'+fraction+'_polyq_d9',
                 'adj_p-val_comparedby_wt_d16_'+fraction+'_polyq_d16',
                 'adj_p-val_comparedby_wt_d19_'+fraction+'_polyq_d19']
    df_out=df.rename(columns=dict(zip(old_names, new_names)))    
    return df_out

#add psuedo p-value for self-comparion of controls to generate corrected_ratios values
def add_psuedo_pvals_aging(df,compared_cols=['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'],fraction_type=['wcl'],
                    sample_types = ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6']):
    for fraction in fraction_type:
        for i in range(0,len(compared_cols)):
            df['p-val_comparedby'+compared_cols[i]+'_'+fraction+sample_types[i]]=1
            df['adj_p-val_comparedby'+compared_cols[i]+'_'+fraction+sample_types[i]]=1
    return df
            
            
df_limma_wcl_0=change_limma_name_aging(df_limma_wcl,fraction='wcl')

df_limma_wcl_new_name=add_psuedo_pvals_aging(df_limma_wcl_0,compared_cols=['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'],
                                             fraction_type=['wcl'],
                    sample_types = ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'])

_display(df_limma_wcl_new_name)


# %% ---- notebook cell ----
#Merge df_protein with limma_p-values of df_protein before exporting to limma

df_4 = df_3.merge(df_limma_wcl_new_name,on='protein id',how='inner')
_display(df_4)


# %% ---- notebook cell ----
#Correct 'TO','SOL','Pel' ratios with 'WCL' ratios, also 'WCL' keep the same ratios with 'WCL', but change col names

df_5 = corrected_ratio_based_sig_protein(df_4,fraction_type=['wcl','to','sol','pel'],
    compared_cols = ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'],
    sample_types =[
        ['_wt_d1','_wt_d6','_wt_d9','_polyq'],
        ['_wt_d6','_wt_d9','_polyq_d6'],
        ['_wt_d9','_polyq_d9'],
        ['_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_polyq_d6','_polyq_d9']
    ])
_display(df_5)



# %% ---- notebook cell ----
#Export corrected 'TO','SOL','PEl' ratios to limma folder for limma analysis

#Export ratios of protein to csv to be ready for Limma analysis

def export(df,fraction_type=['_to','_wcl'],id_index='protein id',prefix='log2_fc_comparedby_'):
    for fraction in fraction_type:
        df_2 = df.set_index(id_index)
        df_3 =df_2.filter(regex=prefix+'[\w]*'+fraction+'[\w]*') 
        df_4 = df_3.sort_index(axis=1)
        file_name = 'polyq_aging_corrected'+fraction+'.csv'
        df_4.to_csv(data_folder/'pel_modify_limma_impute_wtday9_adding_polyq_aging_to_wt_d1/for_limma/'/file_name)

        
# [disabled in script] export(df_5,fraction_type=['_to','_sol','_pel'],id_index='protein id',prefix='corrected_log2_fc_comparedby_')
# %% ---- notebook cell ----
#import corrected_'TO','SOL','PEL' Limma_pvals 
##import TO
limma_to = pd.read_csv(data_folder/'pel_modify_limma_impute_wtday9_adding_polyq_aging_to_wt_d1/from_limma/polyq_aging_corrected_to_limma.csv',
                   sep=',', index_col=0 )
limma_to.index.name = 'protein id'

df_limma_to =limma_to[limma_to.columns[
    pd.Series(limma_to.columns).str.startswith('P.value')]] 

##import SOL
limma_sol = pd.read_csv(data_folder/'pel_modify_limma_impute_wtday9_adding_polyq_aging_to_wt_d1/from_limma/polyq_aging_corrected_sol_limma.csv',
                   sep=',', index_col=0)
limma_sol.index.name = 'protein id'

df_limma_sol =limma_sol[limma_sol.columns[
    pd.Series(limma_sol.columns).str.startswith('P.value')]] 


##import PEL
limma_pel = pd.read_csv(data_folder/'pel_modify_limma_impute_wtday9_adding_polyq_aging_to_wt_d1/from_limma/polyq_aging_corrected_pel_limma.csv',
                   sep=',', index_col=0)
limma_pel.index.name = 'protein id'

df_limma_pel =limma_pel[limma_pel.columns[
    pd.Series(limma_pel.columns).str.startswith('P.value')]] 


#change limma results name to be compatible with the Python version and add psuedo p-val for self-comparison
##TO            
df_limma_to_0=change_limma_name_aging(df_limma_to,fraction='to')

df_limma_to_new_name=add_psuedo_pvals_aging(df_limma_to_0,compared_cols=['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'],
                                             fraction_type=['to'],
                    sample_types = ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'])

## SOL           
df_limma_sol_0=change_limma_name_aging(df_limma_sol,fraction='sol')

df_limma_sol_new_name=add_psuedo_pvals_aging(df_limma_sol_0,compared_cols=['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'],
                                             fraction_type=['sol'],
                    sample_types = ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'])

## PEL           
df_limma_pel_0=change_limma_name_aging(df_limma_pel,fraction='pel')

df_limma_pel_new_name=add_psuedo_pvals_aging(df_limma_pel_0,compared_cols=['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'],
                                             fraction_type=['pel'],
                    sample_types = ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'])




# %% ---- notebook cell ----
#Merge df_corrected_protein (from three blocks above) with corrected_pvales

df_6= df_5.merge(df_limma_to_new_name,on='protein id',how='inner')

df_7 = df_6.merge(df_limma_sol_new_name,on='protein id',how='inner')

df_8 = df_7.merge(df_limma_pel_new_name,on='protein id',how='inner')

#Now this is ready for merging with the final corrected PK data.



# %% ---- notebook cell ----
#import peptide data

file_peptide_scaled = data_folder/'Original/5TMT_analysis_Peptide_Normalized_PK_semi-tryp_TO_INS_WCL_fully-tryp_scaled.tsv'
df_peptide_scaled = pd.read_csv(
        file_peptide_scaled, 
        sep='\t')

#remove contaminants
df_peptide_scaled_remove_contaminants = protein_id_cleanup(df_peptide_scaled,'ProteinId')

#change protein name
df_peptide= change_col_name(df_peptide_scaled_remove_contaminants,replace_str=r' scaled$')
print(list(df_peptide.columns))


#Select PK peptides
df_pk_0 = df_peptide[df_peptide['class']=='PK']
#annotate peptides
df_pk_1 = annotate_peptide(df_pk_0)

#add pk prefix to the required columns
new_names = [(i,'pk_'+i) for i in df_pk_1.iloc[:, 11:29].columns.values]
df_pk_2 = df_pk_1.rename(columns = dict(new_names))

# Select PK columns
df_pk = df_pk_2.iloc[:, np.r_[0:2,8:10,11:29, 34:37]]
#print(df_pk)

#Sum up duplicates based on 'PeptideSequence'
df_single_pk = df_pk.groupby(['peptidesequence'],as_index = False).agg({
                                                     'proteinid':'first','genesymbol':'first',
                                                     'unique/razor':'first',
                                                     'pk_wt_d1_r1':'sum',
                                                     'pk_wt_d1_r2':'sum','pk_wt_d1_r3':'sum',
                                                     'pk_wt_d6_r1':'sum','pk_wt_d6_r2':'sum',
                                                     'pk_wt_d6_r3':'sum','pk_wt_d9_r1':'sum',
                                                     'pk_wt_d9_r2':'sum','pk_wt_d9_r3':'sum',
                                                     'pk_polyq_d1_r1':'sum','pk_polyq_d1_r2':'sum',
                                                     'pk_polyq_d1_r3':'sum','pk_polyq_d6_r1':'sum',
                                                     'pk_polyq_d6_r2':'sum','pk_polyq_d6_r3':'sum',
                                                     'pk_polyq_d9_r1':'sum',
                                                     'pk_polyq_d9_r2':'sum','pk_polyq_d9_r3':'sum',
                                                     'startposition':'first','endposition':'first',
                                                     'peptidetype':'first'})


# %% ---- notebook cell ----
# calculate the ratios of PK peptides

df_9=ratio_calculation(df_single_pk,fraction_type=['pk'],
    compared_cols = ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'],
    sample_types =[
        ['_wt_d1','_wt_d6','_wt_d9','_polyq'],
        ['_wt_d6','_wt_d9','_polyq_d6'],
        ['_wt_d9','_polyq_d9'],
        ['_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_polyq_d6','_polyq_d9']
    ])


# %% ---- notebook cell ----
#Merge with only select the log2_TO data

df_to_only = df_3.set_index('proteinid').filter(regex='log2_fc_comparedby_'+'[\w]*'+'to'+'[\w]*')

df_10 = df_9.merge(df_to_only,on='proteinid', how='left')

#import limma results of only TO 

limma_to_uncorrected = pd.read_csv(data_folder/'pel_modify_limma_impute_wtday9_adding_polyq_aging_to_wt_d1/from_limma/polyq_aging_to_limma.csv',
                   sep=',',index_col=0 )
limma_to_uncorrected.index.name = 'proteinid'

df_limma_to_uncorrected =limma_to_uncorrected[limma_to_uncorrected.columns[
    pd.Series(limma_to_uncorrected.columns).str.startswith('P.value')]] 

#change limma col names of TO

df_limma_to_0_uncorrected=change_limma_name_aging(df_limma_to_uncorrected,fraction='to')

#add psuedo pvals for self-comparison

df_limma_to_new_name_uncorrected=add_psuedo_pvals_aging(df_limma_to_0_uncorrected,
                                                        compared_cols=['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'],
                                             fraction_type=['to'],
                    sample_types = ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'])


#Merge the PK ratios and TO ratios with Limma pvals

df_11 = df_10.merge(df_limma_to_new_name_uncorrected,on='proteinid',how='left')





# %% ---- notebook cell ----
#Correct PK data with TO data (only sig changed proteins)

df_12 = corrected_ratio_based_sig_protein(df_11,fraction_type=['pk'],
    compared_cols = ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'],
    sample_types =[
        ['_wt_d1','_wt_d6','_wt_d9','_polyq'],
        ['_wt_d6','_wt_d9','_polyq_d6'],
        ['_wt_d9','_polyq_d9'],
        ['_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_polyq_d6','_polyq_d9']
    ])
_display(df_12)

# %% ---- notebook cell ----
#Export corrected PK data for Limma analysis

def export(df,fraction_type=['_pk'],id_index='proteinid',prefix='corrected_log2_fc_comparedby_'):
    for fraction in fraction_type:
        df_2 = df.set_index(id_index)
        df_3 =df_2.filter(regex=prefix+'[\w]*'+fraction+'[\w]*') 
        df_4 = df_3.sort_index(axis=1)
        file_name = 'polyq_aging_corrected'+fraction+'.csv'
        df_4.to_csv(data_folder/'pel_modify_limma_impute_wtday9_adding_polyq_aging_to_wt_d1/for_limma/'/file_name)

# [disabled in script] export(df_12,fraction_type=['_pk'],id_index='peptidesequence',prefix='corrected_log2_fc_comparedby_')
# %% ---- notebook cell ----
#import limma corrected_PK data

#import corrected_'PK' Limma_pvals 
##import PK
limma_pk = pd.read_csv(data_folder/'pel_modify_limma_impute_wtday9_adding_polyq_aging_to_wt_d1/from_limma/polyq_aging_corrected_pk_limma.csv',
                   sep=',', index_col=0)
limma_pk.index.name = 'peptidesequence'

df_limma_pk =limma_pk[limma_pk.columns[
    pd.Series(limma_pk.columns).str.startswith('P.value')]] 


#change limma results name to be compatible with the Python version and add psuedo p-val for self-comparison
##TO            
df_limma_pk_0=change_limma_name_aging(df_limma_pk,fraction='pk')

df_limma_pk_new_name=add_psuedo_pvals_aging(df_limma_pk_0,compared_cols=['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'],
                                             fraction_type=['pk'],
                    sample_types = ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'])

_display(df_limma_pk_new_name)


# %% ---- notebook cell ----
#Merge with PK corrected data before exporting

df_13= df_12.merge(df_limma_pk_new_name,left_on='peptidesequence',right_on='peptidesequence',how='inner')
print(df_13.shape)
_display(df_13)

# %% ---- notebook cell ----
#Merge corrected_PK with corrected_protein dataframe
#corrected_df need to drop TO log2 data(uncorrected)

df_drop_to = df_8.drop(columns=df_to_only.columns)

df_14 = df_13.merge(df_drop_to,on='proteinid',how='outer')
_display(df_14)

# %% ---- notebook cell ----
#Calculate the average

df_15 = avg(df_14,fraction_type=['wcl','to','pk','sol','pel'],
                                     compared_cols = ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'],
    sample_types = [
        ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_wt_d6','_wt_d9','_polyq_d6'],
        ['_wt_d9','_polyq_d9'],
        ['_polyq_d1','_polyq_d6','_polyq_d9'],
        ['_polyq_d6','_polyq_d9']
    ])

# %% ---- notebook cell ----
#create uniprot_id

df_15['uniprot_id']=df_15['proteinid'].str.split('|').str[1]

#generate a complete list of genesymbol from pK and proteins
df_15['genesymbol2']=np.where(df_15['gene symbol'].isna(),
                                df_15['genesymbol'],df_15['gene symbol'])
#clean the title of genesymbol to remove cele.
df_15["genesymbol_clean"]= df_15["genesymbol2"].str.replace('CELE_', '')

# %% ---- notebook cell ----
df_final=df_15