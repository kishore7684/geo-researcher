from workspace_help import hint
"""Local Streamlit result viewer. No direct arbitrary filesystem access."""
import io
import re
import requests
import numpy as np
import pandas as pd
import streamlit as st
import altair as alt

def get_file(api, run_id, name):
    response=requests.get(f'{api}/api/dynamic/results/{run_id}/file/{name}',timeout=30)
    response.raise_for_status()
    if len(response.content)>64*1024*1024: raise ValueError('Artifact too large')
    return response.content

def load_dashboard(api):
    from methylation_dashboard import dashboard as methylation_dashboard
    methylation_dashboard(api)
    from multiome_dashboard import dashboard as multiome_dashboard
    multiome_dashboard(api)
    from scientific_report_dashboard import dashboard as report_dashboard
    report_dashboard(api)
    from benchmark_dashboard import dashboard as benchmark_dashboard
    benchmark_dashboard(api)
    from research_bundle_dashboard import dashboard as bundle_dashboard
    bundle_dashboard(api)
    st.divider()
    st.header('Research results dashboard')
    hint('Research results dashboard')
    st.caption('Open a completed local execution. Numerical checks are not independent scientific validation.')
    rid=st.text_input('Completed run ID',value=st.session_state.get('v2_run_id',''),key='v24_result_id', help='Enter the exact 32-character ID from a previously saved execution of this type.')
    if st.button('Load results',key='v24_load', help='Read saved progress and artifacts without launching a new analysis.'):
        if not re.fullmatch(r'[0-9a-f]{32}',rid.strip()):
            st.error('Enter a valid 32-character execution ID.')
        else:
            try:
                with st.spinner('Loading artifacts and numerical audit…'):
                    resp=requests.get(f'{api}/api/dynamic/results/{rid.strip()}',timeout=60)
                    resp.raise_for_status()
                    info=resp.json()
                    files={n:get_file(api,rid.strip(),n) for n in info['files']}
                    st.session_state['v24_loaded']=(info,files)
            except (requests.RequestException,ValueError) as e:
                st.error(f'Unable to load results: {e}')
    payload=st.session_state.get('v24_loaded')
    if not payload: return
    info,files=payload
    if rid.strip()!=info['run_id']: return
    st.subheader(f"{info['accession']} · completed execution")
    st.write(info['objective'])
    st.caption(f"Run {info['run_id']} · Research use only")
    if info.get('result_kind')=='single_cell':
        from single_cell_dashboard import dashboard
        dashboard(api,info,files,get_file,download_all)
        return
    assessment=info['numerical_audit']
    if assessment['status']=='passed':
        st.success('Numerical consistency checks passed. Scientific validation remains pending.')
    elif assessment['status']=='failed':
        st.error('One or more numerical checks failed. Review before interpreting results.')
    else:
        st.warning(f"Numerical audit: {assessment['status']} — {assessment.get('reason','')}")
    if assessment.get('checks'):
        with st.expander('Numerical audit',expanded=True):
            st.dataframe(pd.DataFrame(assessment['checks']),hide_index=True,use_container_width=True)
            if assessment.get('sample_correlation'):
                st.caption('Pearson correlation of log2(raw counts + 1); not proof of replicate independence.')
                st.dataframe(pd.DataFrame(assessment['sample_correlation'],index=assessment['sample_ids'],columns=assessment['sample_ids']).round(4))
    comparison=assessment.get('normalized_workbook_comparison',{})
    if comparison.get('status')=='compared':
        with st.expander('Original normalized expression agreement',expanded=True):
            m=comparison['metrics']
            a,b,c=st.columns(3)
            a.metric('Matched genes',m['matched'])
            b.metric('Pearson r','N/A' if m['pearson'] is None else f"{m['pearson']:.5f}")
            c.metric('Median absolute log2FC difference',f"{m['median_absolute_difference']:.5f}")
            st.caption(comparison['note'])
    if 'deseq2_results.tsv' not in files:
        st.info('No compatible DESeq2 result artifact in this run.')
        download_all(files)
        return
    try:
        results=pd.read_csv(io.BytesIO(files['deseq2_results.tsv']),sep='\t',dtype={'gene_id':str},keep_default_na=False)
        for col in ['log2FoldChange','padj']:
            results[col]=pd.to_numeric(results[col].replace({'NA':np.nan,'NaN':np.nan,'':np.nan}),errors='raise')
        if results.gene_id.str.strip().eq('').any() or results.gene_id.duplicated().any(): raise ValueError('Invalid gene IDs')
    except (ValueError,KeyError) as e:
        st.error(f'Cannot interpret result table: {e}'); download_all(files); return
    a,b=st.columns(2)
    fdr=a.selectbox('Adjusted p-value threshold',[.01,.05,.1],index=1,key='v24_fdr', help='Adjusted p-values account for multiple comparisons. This display filter does not refit the model.')
    effect=b.slider('Minimum absolute log2 fold change',0.0,4.0,1.0,0.25,key='v24_effect', help='Effect-size display threshold; a value of 1 means at least a two-fold change in either direction.')
    lfc=results.log2FoldChange; q=results.padj
    finite=np.isfinite(lfc)&np.isfinite(q)&q.between(0,1)
    sig=finite&(q<fdr)&(lfc.abs()>=effect)
    up=sig&(lfc>0); down=sig&(lfc<0)
    a,b,c,d=st.columns(4)
    a.metric('Genes tested',len(results))
    b.metric('Selected DEGs',int(up.sum()+down.sum()))
    c.metric('Upregulated',int(up.sum()))
    d.metric('Downregulated',int(down.sum()))
    st.caption('Thresholds are display filters; p-values are not recalculated.')
    plot=results.loc[finite,['gene_id','log2FoldChange','padj']].copy()
    plot['status']=np.where(up[finite],'Upregulated',np.where(down[finite],'Downregulated','Other'))
    plot['minus_log10_fdr']=-np.log10(np.maximum(plot.padj,1e-300))
    if len(plot)>25000:
        chosen=plot[plot.status!='Other']
        other=plot[plot.status=='Other']
        plot=pd.concat([chosen.head(20000),other.sample(n=min(len(other),max(0,25000-min(len(chosen),20000))),random_state=42)])
        st.caption('Large table: plot limited to selected genes and sampled background; metrics use all rows.')
    # Inline values bypass Altair default 5,000-row dataframe limit, bounded above.
    colors=alt.Scale(domain=['Upregulated','Downregulated','Other'],range=['#dc2626','#2563eb','#9ca3af'])
    points=alt.Chart(alt.Data(values=plot.to_dict('records'))).mark_circle(size=30,opacity=.68).encode(
        x=alt.X('log2FoldChange:Q',title='log2 fold change'),y=alt.Y('minus_log10_fdr:Q',title='-log10 adjusted p-value'),
        color=alt.Color('status:N',scale=colors),tooltip=['gene_id:N','log2FoldChange:Q','padj:Q','status:N'])
    line=alt.Chart(alt.Data(values=[{'threshold':float(-np.log10(fdr))}])).mark_rule(strokeDash=[5,4]).encode(y='threshold:Q')
    vertical=alt.Chart(alt.Data(values=[{'threshold':effect},{'threshold':-effect}])).mark_rule(strokeDash=[4,4]).encode(x='threshold:Q')
    if not plot.empty:
        st.altair_chart((points+line+vertical).properties(height=420).interactive(),use_container_width=True)
    st.caption('P-values of zero are clipped for display only; hover to inspect gene IDs and effects.')
    selected=results.loc[up|down].sort_values('padj').copy()
    with st.expander('Optional gene annotations'):
        annotation=st.file_uploader('Gene annotation TSV (gene_id, gene_symbol)',type=['tsv','txt'],key='v24_annotation')
        if annotation:
            try:
                if annotation.size>20*1024*1024: raise ValueError('Annotation exceeds 20 MB')
                ann=pd.read_csv(annotation,sep='\t',dtype=str,keep_default_na=False)
                if not {'gene_id','gene_symbol'}.issubset(ann.columns) or ann.gene_id.duplicated().any() or ann.gene_id.str.strip().eq('').any():
                    raise ValueError('Need unique gene_id and gene_symbol columns')
                selected=selected.merge(ann[['gene_id','gene_symbol']],on='gene_id',how='left',validate='one_to_one')
                st.caption('Annotation is user-supplied; gene identifiers matched exactly.')
            except (ValueError,KeyError) as e: st.error(str(e))
    st.subheader('Selected genes')
    st.dataframe(selected,hide_index=True,use_container_width=True)
    st.download_button('Download selected genes (TSV)',selected.to_csv(sep='\t',index=False).encode(),'selected_degs.tsv','text/tab-separated-values')
    st.subheader('Diagnostic plots')
    plots=[n for n in ('pca.png','ma.png','heatmap.png','volcano.png') if n in files]
    for start in range(0,len(plots),2):
        cols=st.columns(2)
        for col,n in zip(cols,plots[start:start+2]): col.image(files[n],caption=n)
    if 'diagnostic_warnings.txt' in files: st.warning(files['diagnostic_warnings.txt'].decode('utf-8','replace'))
    if not all(n in files for n in ('pca.png','ma.png','heatmap.png')):
        st.caption('Some diagnostic plots are unavailable for this run. New v2.4 verified runs attempt these plots; older runs can still be viewed.')
    st.subheader('Research interpretation')
    st.write(f'At the chosen thresholds, {int(up.sum())} genes increase and {int(down.sum())} decrease in the specified treatment relative to control. This is a descriptive summary of the result table, not evidence of causal mechanisms or validated biomarkers.')
    for n in ('methods.txt','report.txt'):
        if n in files:
            with st.expander(n): st.text(files[n].decode('utf-8','replace'))
    publication_comparison(results)
    download_all(files)

def download_all(files):
    st.subheader('Download artifacts')
    for name,data in files.items():
        st.download_button(name,data,name,'image/png' if name.endswith('.png') else 'text/plain',key='v24_download_'+name)

def publication_comparison(results):
    st.subheader('Compare with a publication')
    st.caption('Supply a published gene-level log2 fold-change table for the same organism, contrast and identifier namespace. No automatic conversion or label guess.')
    upload=st.file_uploader('Reference results (TSV or CSV)',type=['tsv','txt','csv'],key='v24_reference')
    if upload is None:return
    try:
        if upload.size>20*1024*1024: raise ValueError('Reference exceeds 20 MB')
        ref=pd.read_csv(upload,sep=',' if upload.name.lower().endswith('.csv') else '\t',dtype=str,keep_default_na=False)
        if len(ref.columns)<2: raise ValueError('Reference needs at least two columns')
        a,b=st.columns(2)
        gene=a.selectbox('Reference gene ID column',list(ref.columns),key='v24_ref_gene')
        fc=b.selectbox('Reference log2 fold-change column',list(ref.columns),index=1,key='v24_ref_fc')
        reverse=st.checkbox('Reference contrast is reversed; negate reference log2FC',key='v24_reverse')
        confirm=st.checkbox('I reviewed organism, gene IDs, treatment/control and log2 scale',key='v24_reference_confirm')
        if not confirm:return
        from backend.services.numerical_audit import compare_reference
        metrics,matched=compare_reference(results,ref,gene,fc,reverse)
        a,b,c=st.columns(3)
        a.metric('Matched genes',f"{metrics['matched']}/{metrics['result_genes']}")
        b.metric('Pearson r','N/A' if metrics['pearson'] is None else f"{metrics['pearson']:.5f}")
        c.metric('Direction agreement',f"{metrics['direction_agreement']:.1%}")
        st.write(f"Reference genes: {metrics['reference_genes']} · Spearman: {metrics['spearman']} · median absolute difference: {metrics['median_absolute_difference']:.4g}")
        p=matched if len(matched)<=15000 else matched.sample(15000,random_state=42)
        st.altair_chart(alt.Chart(alt.Data(values=p.to_dict('records'))).mark_circle(size=22,opacity=.55).encode(
            x=alt.X('reference_log2fc:Q',title='Reference log2 fold change'),y=alt.Y('log2FoldChange:Q',title='Computed log2 fold change'),
            tooltip=['gene_id:N','reference_log2fc:Q','log2FoldChange:Q']).properties(height=360).interactive(),use_container_width=True)
        if len(p)<len(matched):st.caption('Plot is sampled; metrics use all matched genes.')
        st.download_button('Download matched comparison',matched.to_csv(sep='\t',index=False).encode(),'reference_comparison.tsv','text/tab-separated-values')
        st.warning('Agreement does not establish an exact reproduction of statistical tests, causal mechanisms or independent biological validation.')
    except (ValueError,KeyError) as e: st.error(str(e))
