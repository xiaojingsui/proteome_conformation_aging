"""Composite: (a) PN block heatmap with legends to its right, (b) branch composition, (c) within-PN enrichment dot plot.
Order of clusters follows SPEC_ORDER (heatmap order). Expects prot, bgpn, pnp, pn_in in namespace."""
FW, FH = 9.8, 6.6
X = lambda x: x / FW; Y = lambda y: y / FH
fig = plt.figure(figsize=(FW, FH))
df_pn = arrange(prot[prot['branch'] != 'non-pn'])

# ---- (a) heatmap, half height, legends to the right
hm_h, hm_w = 3.35, 2.05
ax_hm, ax_hmb = heatmap_into(fig, [X(1.6), Y(FH - 1.05 - hm_h), X(hm_w), Y(hm_h)], df_pn, 'PN protein conformation')
lg_ax = fig.add_axes([X(1.6 + hm_w + 0.25), Y(FH - 1.05 - hm_h), X(1.3), Y(hm_h)]); lg_ax.axis('off')
hb = [Patch(facecolor=BRANCH_COLOR[b], label=BRANCH_SHORT[b]) for b in BRANCH_ORDER]
lg_ax.legend(handles=hb, loc='upper left', bbox_to_anchor=(0, 1.0), frameon=False, fontsize=7, handlelength=1, handleheight=1,
             labelspacing=0.3, title='PN branch', title_fontsize=7)
cax = fig.add_axes([X(1.6 + hm_w + 0.32), Y(FH - 1.05 - hm_h + 0.05), X(0.8), Y(0.09)])
sm = mpl.cm.ScalarMappable(cmap=HEAT_CMAP, norm=mpl.colors.Normalize(VMIN, VMAX))
cb = fig.colorbar(sm, cax=cax, orientation='horizontal'); cb.set_ticks([0, 1, 2, 3]); cb.outline.set_linewidth(0.5)
cax.tick_params(length=2, width=0.5, labelsize=7); cax.set_title('|log2 FC| conformation', fontsize=7, loc='left', pad=2)

# ---- right column
RX0 = 1.6 + hm_w + 0.25 + 1.3 + 0.55   # inches
# (b) composition
comp = pd.DataFrame({'quantified PN': bgpn['pn_branch'].value_counts()}, index=BRANCH_ORDER).fillna(0)
for s in SPEC_ORDER: comp[s] = pnp.loc[pnp['spec'] == s, 'branch'].value_counts().reindex(BRANCH_ORDER).fillna(0)
frac = comp / comp.sum()
cols = ['quantified PN'] + SPEC_ORDER
axa = fig.add_axes([X(RX0 + 0.45), Y(FH - 0.55 - 1.15), X(2.0), Y(1.15)])
bottom = np.zeros(len(cols))
for b in BRANCH_ORDER:
    axa.bar(range(len(cols)), frac.loc[b, cols].values, bottom=bottom, color=BRANCH_COLOR[b], width=0.75, lw=0)
    bottom += frac.loc[b, cols].values
for i, c in enumerate(cols): axa.text(i, 1.02, f"{int(comp[c].sum())}", ha='center', va='bottom', fontsize=7)
axa.set_xticks(range(len(cols))); axa.set_xticklabels([SPEC_LABEL.get(x, x) for x in cols], rotation=45, ha='right', fontsize=7); axa.set_ylim(0, 1)
axa.set_ylabel('fraction of PN proteins', fontsize=7); axa.tick_params(labelsize=7); apply_house_style(axa)
axa.set_title('PN branch composition of each cluster', loc='left', fontsize=7, pad=10)

# (c) within-PN enrichment dot plot: FDR < 0.05 only, coloured by -log10 FDR, heatmap order, half column spacing
sel = pn_in[(pn_in['fdr'] < 0.05) & (pn_in['level'].isin(['class', 'group']))].copy()
DROP_TERMS = {'Proteasome and associated proteins', 'Marking substrates for selective autophagy', 'TRiC cofactors (PFD/TBC)'}
RENAME_TERMS = {'core particle subunit': 'Proteasome core particle'}
sel = sel[~sel['category'].isin(DROP_TERMS)]
sel['label'] = sel['category'].map(lambda t: RENAME_TERMS.get(t, t))
term_order = sel.groupby('label')['fdr'].min().sort_values().index.tolist()
xs = {b: i for i, b in enumerate(SPEC_ORDER)}; ys = {t: i for i, t in enumerate(term_order)}
dot_w = 0.30 * len(SPEC_ORDER)
axb = fig.add_axes([X(RX0 + 1.5), Y(0.75), X(dot_w), Y(len(term_order) * 0.21)])
FMAX = 6
for _, r in sel.iterrows():
    axb.scatter(xs[r['block']], ys[r['label']], s=8 + r['n_block'] * 2.2, c=[min(-np.log10(r['fdr']), FMAX)], cmap=HEAT_CMAP,
                vmin=0, vmax=FMAX, edgecolors='0.2', linewidths=0.5, zorder=3)
axb.set_xticks(range(len(SPEC_ORDER))); axb.set_xticklabels([SPEC_LABEL[s] for s in SPEC_ORDER], rotation=45, ha='right', fontsize=7)
axb.set_yticks(range(len(term_order))); axb.set_yticklabels(term_order, fontsize=7); axb.invert_yaxis()
axb.set_xlim(-0.6, len(SPEC_ORDER) - 0.4); axb.set_ylim(len(term_order) - 0.4, -0.6)
axb.grid(True, color='0.92', lw=0.5, zorder=0); axb.tick_params(length=0)
for s in axb.spines.values(): s.set_linewidth(0.75)
axb.set_title('PN class / group over-representation\nwithin each cluster (FDR < 0.05; vs 1,052 quantified PN)', loc='left', fontsize=7, pad=8)
cb3 = fig.colorbar(mpl.cm.ScalarMappable(cmap=HEAT_CMAP, norm=mpl.colors.Normalize(0, FMAX)), ax=axb, fraction=0.06, pad=0.06, shrink=0.55, anchor=(0, 1))
cb3.set_label('-log10 FDR', fontsize=7); cb3.ax.tick_params(labelsize=7, length=2)
for n in [2, 10, 30]: axb.scatter([], [], s=8 + n * 2.2, c='0.6', label=str(n))
axb.legend(title='n in cluster', loc='upper left', bbox_to_anchor=(1.05, 0.4), frameon=False, fontsize=7, title_fontsize=7, labelspacing=0.9)
for ax_, l in [(ax_hm, 'a'), (axa, 'b'), (axb, 'c')]: panel_letter(ax_, l)
fig.savefig('Fig6_PN_cluster_enrichment.png', dpi=300, bbox_inches='tight'); fig.savefig('Fig6_PN_cluster_enrichment.svg', bbox_inches='tight')
