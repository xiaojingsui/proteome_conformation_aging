
import sys, os, traceback
from pathlib import Path
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
pd.set_option('display.width', 200); pd.set_option('display.max_columns', 30)
OUTDIR = Path(r'<WORK_DIR>/fig1b_noalpha/nb_runs/new/20260324_polyQ_aging_Python_pel_wt_d9_impute_Limma_D169-PK_solubilityCombined_WCL_volcano_plots_PN')
def display(*a, **k):
    for x in a:
        try: print(x.head(5).to_string() if hasattr(x, 'head') else str(x)[:500])
        except Exception: print(str(x)[:500])
def get_ipython(): return None
_orig_savefig = plt.savefig
def _savefig(fname, *a, **k):
    return _orig_savefig(str(OUTDIR / Path(str(fname)).name), *a, **k)
plt.savefig = _savefig


print('[cell 0]')
try:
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
    pass
except Exception as e:
    print('[cell 0 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 1]')
try:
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
                        df['peptidetype']=='half',-df['conversion_'+col],df['conversion_'+col]) #converision half to opposite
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
    pass
except Exception as e:
    print('[cell 1 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 3]')
try:
    #import protein data
    data_folder = Path('/Users/xiaojingsui/Library/CloudStorage/OneDrive-NorthwesternUniversity/Postdoc_Northwestern/Collaborate with Miguel/dec_19_21/')
    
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
    pass
except Exception as e:
    print('[cell 3 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 4]')
try:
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
    pass
except Exception as e:
    print('[cell 4 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 5]')
try:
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
    pass
except Exception as e:
    print('[cell 5 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 6]')
try:
    list(df_3.columns)
    pass
except Exception as e:
    print('[cell 6 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 7]')
try:
    #Export ratios of protein to csv to be ready for Limma analysis
    
    def export(df,fraction_type=['_to','_wcl'],id_index='protein id',prefix='log2_fc_comparedby_'):
        for fraction in fraction_type:
            df_2 = df.set_index(id_index)
            df_3 =df_2.filter(regex=prefix+'[\w]*'+fraction+'[\w]*') 
            df_4 = df_3.sort_index(axis=1)
            file_name = 'polyq_aging'+fraction+'.csv'
            df_4.to_csv(data_folder/'pel_modify_limma_impute_wtday9_adding_polyq_aging_to_wt_d1/for_limma/'/file_name)
    
            
    export(df_3,fraction_type=['_to','_wcl'],id_index='protein id',prefix='log2_fc_comparedby_')    
    pass
except Exception as e:
    print('[cell 7 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 9]')
try:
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
    
    display(df_limma_wcl_new_name)
    pass
except Exception as e:
    print('[cell 9 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 10]')
try:
    #Merge df_protein with limma_p-values of df_protein before exporting to limma
    
    df_4 = df_3.merge(df_limma_wcl_new_name,on='protein id',how='inner')
    display(df_4)
    pass
except Exception as e:
    print('[cell 10 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 11]')
try:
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
    display(df_5)
    pass
except Exception as e:
    print('[cell 11 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 12]')
try:
    #Export corrected 'TO','SOL','PEl' ratios to limma folder for limma analysis
    
    #Export ratios of protein to csv to be ready for Limma analysis
    
    def export(df,fraction_type=['_to','_wcl'],id_index='protein id',prefix='log2_fc_comparedby_'):
        for fraction in fraction_type:
            df_2 = df.set_index(id_index)
            df_3 =df_2.filter(regex=prefix+'[\w]*'+fraction+'[\w]*') 
            df_4 = df_3.sort_index(axis=1)
            file_name = 'polyq_aging_corrected'+fraction+'.csv'
            df_4.to_csv(data_folder/'pel_modify_limma_impute_wtday9_adding_polyq_aging_to_wt_d1/for_limma/'/file_name)
    
            
    export(df_5,fraction_type=['_to','_sol','_pel'],id_index='protein id',prefix='corrected_log2_fc_comparedby_')    
    pass
except Exception as e:
    print('[cell 12 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 13]')
try:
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
    
    pass
except Exception as e:
    print('[cell 13 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 14]')
try:
    #Merge df_corrected_protein (from three blocks above) with corrected_pvales
    
    df_6= df_5.merge(df_limma_to_new_name,on='protein id',how='inner')
    
    df_7 = df_6.merge(df_limma_sol_new_name,on='protein id',how='inner')
    
    df_8 = df_7.merge(df_limma_pel_new_name,on='protein id',how='inner')
    
    #Now this is ready for merging with the final corrected PK data.
    pass
except Exception as e:
    print('[cell 14 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 16]')
try:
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
    pass
except Exception as e:
    print('[cell 16 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 17]')
try:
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
    pass
except Exception as e:
    print('[cell 17 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 18]')
try:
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
    
    
    pass
except Exception as e:
    print('[cell 18 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 19]')
try:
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
    display(df_12)
    pass
except Exception as e:
    print('[cell 19 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 20]')
try:
    #Export corrected PK data for Limma analysis
    
    def export(df,fraction_type=['_pk'],id_index='proteinid',prefix='corrected_log2_fc_comparedby_'):
        for fraction in fraction_type:
            df_2 = df.set_index(id_index)
            df_3 =df_2.filter(regex=prefix+'[\w]*'+fraction+'[\w]*') 
            df_4 = df_3.sort_index(axis=1)
            file_name = 'polyq_aging_corrected'+fraction+'.csv'
            df_4.to_csv(data_folder/'pel_modify_limma_impute_wtday9_adding_polyq_aging_to_wt_d1/for_limma/'/file_name)
    
    export(df_12,fraction_type=['_pk'],id_index='peptidesequence',prefix='corrected_log2_fc_comparedby_')   
    pass
except Exception as e:
    print('[cell 20 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 21]')
try:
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
    
    display(df_limma_pk_new_name)
    pass
except Exception as e:
    print('[cell 21 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 22]')
try:
    #Merge with PK corrected data before exporting
    
    df_13= df_12.merge(df_limma_pk_new_name,left_on='peptidesequence',right_on='peptidesequence',how='inner')
    print(df_13.shape)
    display(df_13)
    pass
except Exception as e:
    print('[cell 22 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 23]')
try:
    #Merge corrected_PK with corrected_protein dataframe
    #corrected_df need to drop TO log2 data(uncorrected)
    
    df_drop_to = df_8.drop(columns=df_to_only.columns)
    
    df_14 = df_13.merge(df_drop_to,on='proteinid',how='outer')
    display(df_14)
    pass
except Exception as e:
    print('[cell 23 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 24]')
try:
    #Calculate the average
    
    df_15 = avg(df_14,fraction_type=['wcl','to','pk','sol','pel'],
                                         compared_cols = ['_wt_d1','_wt_d6','_wt_d9','_polyq_d1','_polyq_d6'],
        sample_types = [
            ['_wt_d1','_wt_d6','_wt_d9','_polyq'],
            ['_wt_d6','_wt_d9','_polyq_d6'],
            ['_wt_d9','_polyq_d9'],
            ['_polyq_d1','_polyq_d6','_polyq_d9'],
            ['_polyq_d6','_polyq_d9']
        ])
    pass
except Exception as e:
    print('[cell 24 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 25]')
try:
    #create uniprot_id
    
    df_15['uniprot_id']=df_15['proteinid'].str.split('|').str[1]
    
    #generate a complete list of genesymbol from pK and proteins
    df_15['genesymbol2']=np.where(df_15['gene symbol'].isna(),
                                    df_15['genesymbol'],df_15['gene symbol'])
    #clean the title of genesymbol to remove cele.
    df_15["genesymbol_clean"]= df_15["genesymbol2"].str.replace('CELE_', '')
    pass
except Exception as e:
    print('[cell 25 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 26]')
try:
    df_final=df_15
    pass
except Exception as e:
    print('[cell 26 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 27]')
try:
    #Annotate the myofilament and chaperones
    
    #import chaponer and sarcomere list
    #Annotate the myofilament and chaperones
    
    #import chaponer and sarcomere list
    chaperone=pd.read_excel(data_folder/'resource/myosin_ts_annotation_chaperone_sarcomere.xlsx'
                          )
    
    
    df_annotate = df_final.merge(chaperone,
                                   right_on='gene',left_on='genesymbol_clean',how='left')
    
    df_annotate['catergory']=df_annotate['catergory'].fillna('other')
    
    df_annotate['annotate']=df_annotate['annotate'].fillna('other')
    
    df_annotate['annotate_2']=df_annotate['annotate_2'].fillna('other')
    
    df_annotate['annotate_4']=df_annotate['annotate_4'].fillna('other')
    df_annotate['annotate_5']=df_annotate['annotate_5'].fillna('other')
    df_annotate['annotate_7']=df_annotate['annotate_7'].fillna('other')
    df_annotate['annotate_9']=df_annotate['annotate_9'].fillna('other')
    df_annotate['annotate_10']=df_annotate['annotate_10'].fillna('other')
    df_annotate['annotate_12']=df_annotate['annotate_12'].fillna('other')
    df_annotate['annotate_11']=df_annotate['annotate_11'].fillna('other')
    
    
    #display(df_annotate)
    
    
    
    #Maybe highlight unc-54, unc-45, hsp-70, daf-21, hsp-16
    pass
except Exception as e:
    print('[cell 27 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 28]')
try:

    pass
except Exception as e:
    print('[cell 28 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 29]')
try:

    pass
except Exception as e:
    print('[cell 29 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 32]')
try:

    pass
except Exception as e:
    print('[cell 32 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 34]')
try:
    
    
    
    # Identify pel FC columns
    pel_fc_cols = [col for col in df_final.columns if col.startswith("corrected_avg_log2_fc_comparedby_") and "_pel_" in col]
    
    # Process each pel/sol pair using vectorized operations
    for pel_col in pel_fc_cols:
        sol_col = pel_col.replace("_pel_", "_sol_")
        base = pel_col.replace("corrected_avg_log2_fc_comparedby_", "")
        
        adj_pval_pel = f"adj_p-val_comparedby_{base}"
        pval_pel = f"p-val_comparedby_{base}"
        adj_pval_sol = adj_pval_pel.replace("_pel_", "_sol_")
        pval_sol = pval_pel.replace("_pel_", "_sol_")
        peptides_sol = 'sol peptides'
        peptides_pel = 'pel peptides'
        
        # New solubility column names
        solubility_fc = f"corrected_avg_log2_fc_comparedby_{base.replace('_pel_', '_solubility_')}"
        solubility_adj_pval = f"adj_p-val_comparedby_{base.replace('_pel_', '_solubility_')}"
        solubility_pval = f"p-val_comparedby_{base.replace('_pel_', '_solubility_')}"
        solubility_peptides = 'solubility peptides'
        
        # Extract columns as arrays for fast computation
        pel_val = df_final[pel_col].values
        sol_val = -df_final[sol_col].values #convert sol to the same directi
        ap_pel = df_final.get(adj_pval_pel, pd.Series([np.nan] * len(df_final))).values
        pv_pel = df_final.get(pval_pel, pd.Series([np.nan] * len(df_final))).values
        ap_sol = df_final.get(adj_pval_sol, pd.Series([np.nan] * len(df_final))).values
        pv_sol = df_final.get(pval_sol, pd.Series([np.nan] * len(df_final))).values
    
        # Create mask for decisions
        pel_is_nan = pd.isna(pel_val)
        pel_significant = ap_pel <= 0.05
        sol_significant = ap_sol <= 0.05
    
        # Decision logic in vectorized form
        combined_fc = np.where(pel_is_nan, sol_val,
                        np.where(pel_significant, pel_val,
                        np.where(sol_significant, sol_val, pel_val)))
    
        combined_adj_pval = np.where(pel_is_nan, ap_sol,
                              np.where(pel_significant, ap_pel,
                              np.where(sol_significant, ap_sol, ap_pel)))
    
        combined_pval = np.where(pel_is_nan, pv_sol,
                          np.where(pel_significant, pv_pel,
                          np.where(sol_significant, pv_sol, pv_pel)))
    
        # Assign to new columns
        df_final[solubility_fc] = -combined_fc
        df_final[solubility_adj_pval] = combined_adj_pval
        df_final[solubility_pval] = combined_pval
    
    df_final['solubility peptides'] = df_final['pel peptides'].fillna(0) + df_final['sol peptides'].fillna(0)
    display(df_final)
    pass
except Exception as e:
    print('[cell 34 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 35]')
try:
    data_folder_1 = Path('/Users/xiaojingsui/Library/CloudStorage/OneDrive-NorthwesternUniversity/Postdoc_Northwestern/Collaborate with Miguel/summary/celegans_pn/')
    
    
    excel_path = data_folder_1 / 'working_ver_with_symbols.csv'
    
    
    tissue_merged=pd.read_csv(excel_path
                          )   
    
    #display(tissue_merged)
        
    df_pn = df_final.merge(tissue_merged, left_on='genesymbol_clean',right_on='symbol_ncbi',how='left')
    
    df_pn['branch']=df_pn['branch'].fillna('non-pn')
    pass
except Exception as e:
    print('[cell 35 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 36]')
try:

    pass
except Exception as e:
    print('[cell 36 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 37]')
try:

    pass
except Exception as e:
    print('[cell 37 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 38]')
try:

    pass
except Exception as e:
    print('[cell 38 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 39]')
try:

    pass
except Exception as e:
    print('[cell 39 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 41]')
try:
    import matplotlib.pyplot as plt
    import seaborn as sns
    import numpy as np
    
    def vol_plot_peptide_pn(df_all, comp_col = '_wt_d1',
                            day='d6', # Pass 'd6', 'd9', etc.
                            pval_thres=0.05, 
                            fc_thres=2,
                            file_name=None, # Will auto-generate based on 'day' if left as None
                            fraction='pk',
                            data_folder=None):
        
        # 1. Handle Branch Column NaNs
        if 'branch' in df_all.columns:
            df_all['branch'] = df_all['branch'].fillna('non-pn')
        else:
            raise KeyError("The input dataframe must contain a 'branch' column.")
    
        # 2. Define Dynamic Column Strings based on the 'day' parameter
        
        sample_col = f'_wt_{day}'
        x_col = f'corrected_avg_log2_fc_comparedby{comp_col}_{fraction}{sample_col}'
        y_col_raw = f'adj_p-val_comparedby{comp_col}_{fraction}{sample_col}'
        
        # Auto-generate filename if not provided
        if file_name is None:
            file_name = f'peptide_volcano_pn_{day}.png'
    
        # 3. Identify Significant Peptides for D1 vs the selected Day
        df_sig = peptide_sele_sig_fc(
            df_all, pval_thres=pval_thres, fc_thres_protein=fc_thres,
            fraction_type=[fraction], compared_cols=[comp_col], 
            sample_types=[[sample_col]], groupby_index='peptidesequence',
            fc_thres_pk=fc_thres, peptide_type=['full', 'half']
        ).reset_index()
    
        # 4. Filter Dataframe for Plotting Layers based on Significance and Branch
        sig_peptides = set(df_sig['peptidesequence'])
        
        # Layer 1: Not significant
        df_non_sig = df_all[~df_all['peptidesequence'].isin(sig_peptides)]
        
        # Layer 2: Significant, but marked as 'non-pn'
        df_sig_non_pn = df_all[(df_all['peptidesequence'].isin(sig_peptides)) & 
                               (df_all['branch'] == 'non-pn')]
                               
        # Layer 3: Significant, and belongs to a PN branch 
        df_sig_pn = df_all[(df_all['peptidesequence'].isin(sig_peptides)) & 
                           (df_all['branch'] != 'non-pn')]
    
        # 5. Plotting
        fig, ax = plt.subplots(figsize=(1.2, 1.2))
    
        # Plot Layer 1: Non-significant (Gainsboro)
        sns.scatterplot(data=df_non_sig, x=x_col, y=-np.log10(df_non_sig[y_col_raw]),
                        color='gainsboro', alpha=1, s=5, label='Non-sig', rasterized=False, ax=ax)
    
        # Plot Layer 2: Significant, Non-PN (Crimson)
        sns.scatterplot(data=df_sig_non_pn, x=x_col, y=-np.log10(df_sig_non_pn[y_col_raw]),
                        color='black', alpha=1, s=5, label='Sig (non-PN)', rasterized=False, ax=ax)
                        
        # Plot Layer 3: Significant, PN (Highlighted Color - e.g., Blue)
        sns.scatterplot(data=df_sig_pn, x=x_col, y=-np.log10(df_sig_pn[y_col_raw]),
                        color='crimson', alpha=1, s=5, label='Sig (PN)', rasterized=False, ax=ax)
    
        # 6. Formatting Axes and Spines
        ax.set_xlim(-10, 10)
        ax.set_ylim(0, 35)
        
        ax.set_xticks(np.arange(-10, 11, step=5))
        ax.set_yticks(np.arange(0, 36, step=5))
        
        # Force ticks ON and visible
        ax.xaxis.set_tick_params(which='both', bottom=True, top=False)
        ax.yaxis.set_tick_params(which='both', left=True, right=False)
        ax.tick_params(axis='both', which='major', labelsize=7, length=2, width=0.75, color='black', direction='out')
        
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        for spine in ax.spines.values():
            spine.set_linewidth(0.5)
    
        # 7. Dynamic Labels
        # Capitalize the day parameter for the axis label (e.g., 'd6' becomes 'D6')
        display_day = day.upper()
        ax.set_xlabel(rf'Log$_2$ ({display_day}/D1)', fontsize=7, labelpad=2)
        ax.set_ylabel(r'–Log$_{10}$ (adj p-val)', fontsize=7, labelpad=0)
    
        # 8. Add Threshold Lines
        log2_fc_thres = np.log2(fc_thres) 
        
        ax.axvline(x=log2_fc_thres, color='grey', linestyle='--', linewidth=0.75, alpha=1)
        ax.axvline(x=-log2_fc_thres, color='grey', linestyle='--', linewidth=0.75, alpha=1)
        ax.axhline(y=-np.log10(pval_thres), color='grey', linestyle='--', linewidth=0.75, alpha=1)
    
        # 9. Legend Adjustment
        ax.legend(
            bbox_to_anchor=(1.05, 1), loc='upper left', 
            borderaxespad=0, title=None, frameon=False, fontsize=7
        )
    
        # 10. Save and Show
        if data_folder is not None:
            plt.savefig(data_folder / 'analyzed' / file_name, bbox_inches='tight', dpi=300)
        
        plt.show()
        return fig, ax
    pass
except Exception as e:
    print('[cell 41 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 42]')
try:
    vol_plot_peptide_pn(df_pn, comp_col = '_wt_d1',
                            day='d6', # Pass 'd6', 'd9', etc.
                            pval_thres=0.05, 
                            fc_thres=2,
                            file_name='pk_volcano_pn_d6.svg', # Will auto-generate based on 'day' if left as None
                            fraction='pk',
                            data_folder=data_folder)
    pass
except Exception as e:
    print('[cell 42 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 43]')
try:
    vol_plot_peptide_pn(df_pn, comp_col = '_wt_d1',
                            day='d9', # Pass 'd6', 'd9', etc.
                            pval_thres=0.05, 
                            fc_thres=2,
                            file_name='pk_volcano_pn_d9.svg', # Will auto-generate based on 'day' if left as None
                            fraction='pk',
                            data_folder=data_folder)
    pass
except Exception as e:
    print('[cell 43 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 44]')
try:
    vol_plot_peptide_pn(df_pn, comp_col = '_wt_d6',
                            day='d9', # Pass 'd6', 'd9', etc.
                            pval_thres=0.05, 
                            fc_thres=2,
                            file_name=None, # Will auto-generate based on 'day' if left as None
                            fraction='pk',
                            data_folder=data_folder)
    pass
except Exception as e:
    print('[cell 44 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 46]')
try:
    import matplotlib.pyplot as plt
    import seaborn as sns
    import numpy as np
    
    def vol_plot_protein_pn(df_all, comp_base_col = '_wt_d1',
                                       day='d6', # Pass 'd6', 'd9', etc.
                                       pval_thres=0.05, 
                                       fc_thres=2,
                                       file_name=None, # Auto-generates if left None
                                       fraction='pk',
                                       feature_col='protein', 
                                       data_folder=None): 
        
        # 1. Handle Branch Column NaNs
        if 'branch' in df_all.columns:
            df_all['branch'] = df_all['branch'].fillna('non-pn')
        else:
            raise KeyError("The input dataframe must contain a 'branch' column.")
    
        # 2. Handle single string vs list of fractions to prevent nested lists
        if isinstance(fraction, str):
            fraction_list = [fraction]
        else:
            fraction_list = list(fraction)
    
        # 3. Define Base Columns based on the 'day' parameter
        
        sample_col = f'_wt_{day}'
        
        # Auto-generate filename if not provided
        if file_name is None:
            file_name = f'protein_volcano_pn_{day}.png'
    
        # 4. Identify Significant Proteins for D1 vs Selected Day
        df_sig = protein_sele_sig_fc(
            df_all, pval_thres=pval_thres, fc_thres_protein=fc_thres,
            fraction_type=fraction_list, compared_cols=[comp_base_col], 
            sample_types=[[sample_col]], groupby_index=feature_col,
            fc_thres_pk=fc_thres, peptide_type=['full', 'half']
        ).reset_index()
    
        # 5. Filter Dataframe for Plotting Layers based on Significance and Branch
        sig_proteins = set(df_sig[feature_col])
        
        df_non_sig = df_all[~df_all[feature_col].isin(sig_proteins)]
        
        df_sig_non_pn = df_all[(df_all[feature_col].isin(sig_proteins)) & 
                               (df_all['branch'] == 'non-pn')]
                               
        df_sig_pn = df_all[(df_all[feature_col].isin(sig_proteins)) & 
                           (df_all['branch'] != 'non-pn')]
    
        # 6. Plotting
        fig, ax = plt.subplots(figsize=(1.2, 1.2))
    
        # Loop through each fraction to plot its respective X and Y columns
        for idx, frac in enumerate(fraction_list):
            x_col = f'corrected_avg_log2_fc_comparedby{comp_base_col}_{frac}{sample_col}'
            y_col_raw = f'adj_p-val_comparedby{comp_base_col}_{frac}{sample_col}'
    
            # Only attach labels on the first iteration to avoid duplicate legend entries
            label_pn = 'Sig (PN)' if idx == 0 else None
            label_non_pn = 'Sig (non-PN)' if idx == 0 else None
            label_non_sig = 'Non-sig' if idx == 0 else None
            
    
            # Layer 1: Non-significant (Gainsboro)
            sns.scatterplot(data=df_non_sig, x=x_col, y=-np.log10(df_non_sig[y_col_raw]),
                            color='gainsboro', alpha=1, s=5, label=label_non_sig,rasterized=False, ax=ax)
    
            # Layer 2: Significant, Non-PN (Crimson)
            sns.scatterplot(data=df_sig_non_pn, x=x_col, y=-np.log10(df_sig_non_pn[y_col_raw]),
                            color='black', alpha=1, s=5, label=label_non_pn, rasterized=False, ax=ax)
    
            # Layer 3: Significant, PN (highlight colour #206BAE)
            sns.scatterplot(data=df_sig_pn, x=x_col, y=-np.log10(df_sig_pn[y_col_raw]),
                            color='crimson', alpha=1, s=5, label=label_pn, rasterized=False, ax=ax)
    
    
        # 7. Formatting Axes and Spines
        ax.set_xlim(-10, 10)
        ax.set_ylim(0, 35)
        
        ax.set_xticks(np.arange(-10, 11, step=5))
        ax.set_yticks(np.arange(0, 36, step=5))
        
        ax.xaxis.set_tick_params(which='both', bottom=True, top=False)
        ax.yaxis.set_tick_params(which='both', left=True, right=False)
        ax.tick_params(axis='both', which='major', labelsize=7, length=2, width=0.75, color='black', direction='out')
        
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        for spine in ax.spines.values():
            spine.set_linewidth(0.5)
    
        # 8. Dynamic Labels
        display_day = day.upper()
        ax.set_xlabel(rf'Log$_2$ ({display_day}/D1)', fontsize=7, labelpad=2)
        ax.set_ylabel(r'–Log$_{10}$ (adj p-val)', fontsize=7, labelpad=0)
    
        # 9. Add Threshold Lines
        log2_fc_thres = np.log2(fc_thres) 
        
        ax.axvline(x=log2_fc_thres, color='grey', linestyle='--', linewidth=0.75, alpha=1)
        ax.axvline(x=-log2_fc_thres, color='grey', linestyle='--', linewidth=0.75, alpha=1)
        ax.axhline(y=-np.log10(pval_thres), color='grey', linestyle='--', linewidth=0.75, alpha=1)
    
        # 10. Legend Adjustment (Moved Outside)
        ax.legend(
            bbox_to_anchor=(1.05, 1), loc='upper left', 
            borderaxespad=0, title=None, frameon=False, fontsize=7
        )
    
        # 11. Save and Show
        if data_folder is not None:
            plt.savefig(data_folder / 'analyzed' / file_name, bbox_inches='tight', dpi=300)
        
        plt.show()
        return fig, ax
    pass
except Exception as e:
    print('[cell 46 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 47]')
try:
    vol_plot_protein_pn(df_pn, comp_base_col = '_wt_d1',
                                       day='d6', # Pass 'd6', 'd9', etc.
                                       pval_thres=0.05, 
                                       fc_thres=2,
                                       file_name='solubility_volcano_pn_d6.svg', # Auto-generates if left None
                                       fraction='solubility',
                                       feature_col='proteinid', 
                                       data_folder=data_folder)
    pass
except Exception as e:
    print('[cell 47 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 48]')
try:
    vol_plot_protein_pn(df_pn, comp_base_col = '_wt_d1',
                                       day='d9', # Pass 'd6', 'd9', etc.
                                       pval_thres=0.05, 
                                       fc_thres=2,
                                       file_name='solubility_volcano_pn_d9.svg', # Auto-generates if left None
                                       fraction='solubility',
                                       feature_col='proteinid', 
                                       data_folder=data_folder)
    pass
except Exception as e:
    print('[cell 48 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 49]')
try:
    vol_plot_protein_pn(df_pn, comp_base_col = '_wt_d6',
                                       day='d9', # Pass 'd6', 'd9', etc.
                                       pval_thres=0.05, 
                                       fc_thres=2,
                                       file_name=None, # Auto-generates if left None
                                       fraction='solubility',
                                       feature_col='proteinid', 
                                       data_folder=data_folder)
    pass
except Exception as e:
    print('[cell 49 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 50]')
try:
    vol_plot_protein_pn(df_pn, comp_base_col = '_wt_d1',
                                       day='d6', # Pass 'd6', 'd9', etc.
                                       pval_thres=0.05, 
                                       fc_thres=2,
                                       file_name='total_volcano_pn_d6.svg', # Auto-generates if left None
                                       fraction='wcl',
                                       feature_col='proteinid', 
                                       data_folder=data_folder)
    pass
except Exception as e:
    print('[cell 50 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 51]')
try:
    vol_plot_protein_pn(df_pn, comp_base_col = '_wt_d1',
                                       day='d9', # Pass 'd6', 'd9', etc.
                                       pval_thres=0.05, 
                                       fc_thres=2,
                                       file_name='total_volcano_pn_d9.svg', # Auto-generates if left None
                                       fraction='wcl',
                                       feature_col='proteinid', 
                                       data_folder=data_folder)
    pass
except Exception as e:
    print('[cell 51 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 52]')
try:
    vol_plot_protein_pn(df_pn, comp_base_col = '_wt_d6',
                                       day='d9', # Pass 'd6', 'd9', etc.
                                       pval_thres=0.05, 
                                       fc_thres=2,
                                       file_name=None, # Auto-generates if left None
                                       fraction='wcl',
                                       feature_col='proteinid', 
                                       data_folder=None)
    pass
except Exception as e:
    print('[cell 52 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)

print('[cell 53]')
try:

    pass
except Exception as e:
    print('[cell 53 ERROR]', type(e).__name__, str(e)[:300]); traceback.print_exc(limit=1)