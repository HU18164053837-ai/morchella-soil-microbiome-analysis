from common import *
def main():
    path=OUT/'FungalTraits_Polme2020_TableS1.xlsx'
    audited=read(OUT/'Input_Audit.tsv')
    assert sha(path) in set(audited.sha256)
    t=pd.read_excel(path,sheet_name='data')
    t=t[t.GENUS.notna()].assign(GENUS=lambda z:z.GENUS.str.strip())
    known=set(t.GENUS)
    qual=t[t.primary_lifestyle.notna() & ~t.primary_lifestyle.eq('unspecified')]
    multiple=qual.groupby('GENUS').primary_lifestyle.nunique()
    lookup=qual[qual.GENUS.isin(multiple.index[multiple==1])].drop_duplicates('GENUS').set_index('GENUS').primary_lifestyle
    cov=[]; vals=[]; mapping=[]
    for k in SYSTEM:
        m,x,t=cohort(k)
        z=residual(x,t)
        tax=clean(t.Genus).loc[z.columns]
        hit=tax.map(lookup)
        status=np.where(tax.eq(''),'No genus',np.where(~tax.isin(known),'Genus absent from FungalTraits',np.where(tax.isin(multiple.index[multiple>1]),'Conflicting lifestyles',np.where(hit.isna(),'No resolved primary lifestyle','Assigned'))))
        p=props(z.values)
        keep=hit.notna().values
        genus_matched=tax.isin(known).values
        for i,id in enumerate(z.index):
            seen=z.values[i]>0
            cov.append(dict(system=SYSTEM[k],sample=id,unit=m.loc[id,'treatment'],stage=m.loc[id,'stage'],residual_reads=int(z.values[i].sum()),
                      detected_ASVs=int(seen.sum()),database_match_read_pct=100*p[i,genus_matched].sum(),database_match_ASV_pct=100*(seen&genus_matched).sum()/seen.sum(),
                      assigned_read_pct=100*p[i,keep].sum(),assigned_ASV_pct=100*(seen&keep).sum()/seen.sum()))
            for lab in sorted(set(hit.fillna('Unassigned / unmapped'))):
                vals.append(dict(system=SYSTEM[k],sample=id,unit=m.loc[id,'treatment'],stage=m.loc[id,'stage'],
                                 lifestyle=lab,percentage=100*p[i,hit.fillna('Unassigned / unmapped').eq(lab).values].sum()))
        mapping.extend(dict(system=SYSTEM[k],ASV=id,genus=g,lifestyle=h,match_status=s,residual_reads=int(n)) for id,g,h,s,n in zip(z.columns,tax,hit,status,z.sum()))
    a=pd.DataFrame(vals)
    all_lifestyles=sorted(a.lifestyle.unique())
    wide=a.pivot(index=['system','sample','unit','stage'],columns='lifestyle',values='percentage').reindex(columns=all_lifestyles).fillna(0)
    assert np.allclose(wide.sum(1),100)
    rarity=wide.groupby('system').mean().max()
    rare=set(rarity[rarity<1].index)-{'Unassigned / unmapped'}
    grouped=wide.drop(columns=list(rare)).copy()
    grouped['Other assigned guilds']=wide.loc[:,sorted(rare)].sum(1)
    long=grouped.reset_index().melt(id_vars=['system','sample','unit','stage'],var_name='guild',value_name='percentage')
    save(long,'Residual_FungalTraits_Guilds_BySample')
    save(long.groupby(['system','unit','stage','guild']).percentage.agg(n='size',mean_pct='mean',sd_pct='std').reset_index(),'Residual_FungalTraits_Guilds')
    g=long.query("system=='Greenhouse soil'").assign(pair=lambda z:z['sample'].str[1:]).pivot(index=['unit','pair','guild'],columns='stage',values='percentage').reset_index()
    g['A_minus_M_pp']=g.A-g.M
    save(g,'Residual_FungalTraits_Paired_Shifts')
    save(g.groupby(['unit','guild']).A_minus_M_pp.agg(n='size',mean_change_pp='mean',sd_change_pp='std').reset_index(),'Residual_FungalTraits_Greenhouse_Shifts')
    save(cov,'FungalTraits_Coverage_Audit');save(mapping,'FungalTraits_ASV_Mapping')
    save([dict(primary_lifestyle=x,display='Other assigned guilds' if x in rare else x,max_system_mean_pct=rarity[x]) for x in all_lifestyles],'FungalTraits_Lifestyle_Display_Rules')
if __name__=='__main__':main()

