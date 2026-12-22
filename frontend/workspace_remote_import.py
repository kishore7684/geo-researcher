"""Small project panel; the file body never passes through Streamlit."""
import streamlit as st

def import_panel(pid,call,refresh):
    path='/projects/'+pid+'/imports'
    with st.expander('Import public dataset from download link',expanded=True):
        st.caption('The backend downloads the file directly into this project. No local download or re-upload needed.')
        st.caption('Supported direct public links: GEO/NCBI, EMBL-EBI, Zenodo, raw GitHub, public Google Cloud Storage and approved Figshare hosts. Additional hosts may be configured by the administrator. Redirects must also use approved hosts; landing pages, private links and archives are not supported.')
        st.caption('Up to 128 MiB per remote file, limited by remaining project/account allowance and disk space. 2–3 GB requires the planned cloud storage and execution upgrade.')
        with st.form('remote_import_'+pid):
            url=st.text_input('Public direct download URL',placeholder='https://ftp.ncbi.nlm.nih.gov/geo/series/.../suppl/counts.xlsx',help='Copy the actual data-file link, not the study or article page. Official GEO FTP links are converted to HTTPS.')
            name=st.text_input('Save as (optional)',placeholder='counts.tsv.gz',help='Usually the file name is taken from the URL. For opaque file IDs enter the actual supported data filename and extension.')
            if st.form_submit_button('Download into project'):
                result=call('POST',path,json={'url':url,'name':name})
                st.session_state.pop('count_review_'+pid,None)
                st.success('Import started: '+result['name'])
                refresh()
        recent=call('GET',path)
        if not recent:return
        if st.button('Refresh download status',key='refresh_import_'+pid):
            st.session_state.pop('count_review_'+pid,None)
            refresh()
        for item in recent[:8]:
            status=item['status'];size=item['bytes'];total=item.get('total')
            st.write(f"**{item['name']}** · {status}")
            if status=='downloading':
                if total:
                    st.progress(min(1.,size/total),text=f"{size/1024**2:.1f} / {total/1024**2:.1f} MiB")
                else:
                    st.caption(f"{size/1024**2:.1f} MiB received; remote size not yet known.")
                if st.button('Cancel download',key='cancel_import_'+item['id']):
                    call('POST',path+'/'+item['id']+'/cancel',json={})
                    refresh()
            elif status=='completed':
                st.caption(f"{size/1024**2:.2f} MiB downloaded. Available in processed input files below if not subsequently removed.")
                st.caption('Source: '+item['url'])
                if item.get('final_url')!=item['url']:st.caption('Final source: '+(item.get('final_url') or ''))
                st.caption('SHA-256: '+(item.get('sha256') or ''))
            if item.get('error'):
                st.caption(item['error'])
