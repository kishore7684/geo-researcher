"""Owner-scoped reviewed input wizard. No invented biological unit fields."""
import hashlib
import pandas as pd
import streamlit as st

def wizard(pid,accession,call):
    base='/projects/'+pid
    key='count_review_'+pid
    with st.expander('Review RNA-seq counts and experimental design',expanded=True):
        st.caption('Use this for raw gene-level bulk RNA-seq counts, including ordinary sample names without a raw suffix. Numerical compatibility is not evidence of biological independence.')
        if accession:st.markdown(f'[Review GEO study and sample records](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={accession})')
        else:st.caption('Custom dataset: review the original study, experiment records, or data provider documentation.')
        if st.button('Inspect project count tables',key=key+'_inspect',help='Scan complete bounded tables and identify candidate gene/sample columns.'):
            with st.spinner('Inspecting count tables…'):
                st.session_state[key]=call('GET',base+'/count-review',timeout=120)
        data=st.session_state.get(key)
        if not data: return None
        if data.get('review_error'):st.warning('Saved review is not valid: '+data['review_error'])
        tables=[t for t in data['tables'] if t['complete'] and len(t['integer_columns'])>=4 and t['file']!='sample_metadata.tsv']
        if not tables:
            st.warning('No completely profiled table with at least four integer-compatible sample columns. Inspect data format and bounds.')
            return data.get('review')
        i=st.selectbox('Count table',range(len(tables)),format_func=lambda i:f"{tables[i]['file']} / {tables[i]['sheet']} ({tables[i]['rows']:,} rows)",key=key+'_table')
        t=tables[i];wid=hashlib.sha256(repr((pid,t['file'],t['sheet'],t['columns'])).encode()).hexdigest()[:16]
        saved=data.get('review')
        same=saved and saved['count_spec']['file']==t['file'] and saved['count_spec']['sheet']==t['sheet']
        columns=t['columns'];gene_default=saved['count_spec']['id'] if same else next((x for x in columns if x.casefold() in ('gene','gene_id','geneid','feature.ids','id')),columns[0])
        gene=st.selectbox('Gene identifier column',columns,index=columns.index(gene_default) if gene_default in columns else 0,key=wid+'_gene',help='Select the feature identifier, not a sample or annotation count.')
        options=[c for c in t['integer_columns'] if c!=gene]
        default=[c for c in (saved['count_spec']['columns'] if same else t['raw_labeled'] or options) if c in options]
        chosen=st.multiselect('Sample count columns',options,default=default,key=wid+'_samples',help='Review every selected column. Exclude numerical annotation fields and normalized data; a subset is allowed.')
        st.caption(f"{len(chosen)} selected; {t['rows']:,} rows profiled. Column names alone do not establish raw counts.")
        if len(chosen)<4:return saved
        existing={r['sample_id']:r for r in data.get('existing_metadata',[])}
        hints=data.get('condition_suggestions',{})
        initial=pd.DataFrame([{'sample_id':c,'condition':existing.get(c,{}).get('condition',hints.get(c,'')),'biological_unit':existing.get(c,{}).get('biological_unit','')} for c in chosen])
        edit=hashlib.sha256(repr((wid,gene,chosen)).encode()).hexdigest()[:16]
        st.write('Review sample groups and biological units')
        st.caption('Suggested conditions come from column names and may be wrong. Fill verified biological unit identifiers from study records. Do not use sample numbers as proof of independence. This simple workflow is not suitable for paired, repeated or batch-adjusted designs.')
        rows=st.data_editor(initial,disabled=['sample_id'],num_rows='fixed',hide_index=True,use_container_width=True,key=edit+'_rows')
        evidence=st.text_area('Study evidence for raw counts, mapping and independent experimental units',key=edit+'_evidence',max_chars=2000,help='Record source documentation and why the selected independent-group design is appropriate.')
        confirm=st.checkbox('I reviewed the raw-count provenance, condition mapping, independent biological units and suitability of a condition-only model',key=edit+'_confirm')
        overwrite=False
        if data['metadata_exists'] or data['selection_exists']:
            overwrite=st.checkbox('Replace existing reviewed metadata and selection (frozen jobs unchanged)',key=edit+'_overwrite')
        if st.button('Save reviewed count selection',key=edit+'_save',disabled=not confirm):
            payload=dict(selection=dict(file=t['file'],sheet=t['sheet'],id=gene,columns=chosen,raw_counts_reviewed=confirm),rows=rows.fillna('').astype(str).to_dict('records'),confirmed=confirm,overwrite=overwrite,evidence_note=evidence)
            with st.spinner('Validating and saving reviewed files…'):
                result=call('POST',base+'/count-review',json=payload,timeout=120)
            data.update(review=result,existing_metadata=result['rows'],metadata_exists=True,selection_exists=True,review_error=None)
            st.session_state[key]=data
            st.success('Count selection and sample metadata saved. Select a contrast below.')
        return data.get('review')

def contrast_controls(pid,review,cfg,call):
    if not review:return
    groups=review['conditions']
    if len(groups)<2:return
    st.subheader('Queue reviewed DESeq2 contrast')
    st.caption('Uses the saved review, not unsaved edits. One simple two-group DESeq2 comparison per job. This bypasses LLM code generation for analysis; edgeR and GSEA are not included.')
    a,b=st.columns(2)
    with a:treatment=st.selectbox('Treatment group',groups,index=1,key='review_treatment_'+pid,help='Numerator of log2 fold change.')
    with b:control=st.selectbox('Control group',groups,index=0,key='review_control_'+pid,help='Reference group.')
    st.code(f'DESeq2 verified two-group: {treatment} vs {control}',language=None)
    if st.button('Queue reviewed contrast',key='review_submit_'+pid,type='primary',disabled=treatment==control):
        job=call('POST','/projects/'+pid+'/contrast-jobs',json=dict(cfg,treatment=treatment,control=control),timeout=120)
        st.success('Queued reviewed contrast '+job['id'])
