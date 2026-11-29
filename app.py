import datetime as dt
import numpy as np
import pandas as pd
import streamlit as st
import plotly.express as px
import plotly.graph_objects as go
import model as m

st.set_page_config(page_title='TaniAir | Irigasi Cerdas',page_icon='💧',layout='wide')
st.markdown('''<style>@import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&family=Plus+Jakarta+Sans:wght@500;600;700;800&display=swap'); html,body,[class*="st-"]{font-family:Inter,sans-serif} h1,h2,h3{font-family:"Plus Jakarta Sans",sans-serif!important} [data-testid="stMetric"]{background:#fff;border:1px solid #dce7de;padding:18px;border-radius:14px} .hero{background:linear-gradient(110deg,#164d3b,#397f63);color:white;padding:28px;border-radius:18px;margin-bottom:20px}.hero h1{color:white;margin:0}.hero p{color:#e2f2e6;margin:8px 0 0}</style>''',unsafe_allow_html=True)
# Initialization is intentionally per execution: model functions share weather globals.
try:
    c,meta=m.inisialisasi()
except Exception as e:
    st.error(f'Data cuaca gagal dimuat: {e}'); st.stop()
monthly=c.groupby([c.index.year,c.index.month])[['et0','hujan']].sum().groupby(level=1).mean()
monthly.index=m.BULAN
old,wet,dry=m.tipe_oldeman(monthly.hujan.values)
st.sidebar.title('💧 TaniAir')
st.sidebar.caption('Jatinangor · Sumedang')
page=st.sidebar.radio('Navigasi',['Beranda','Kalkulator irigasi','Agroklimat','Database tanaman','Metodologi'])
st.sidebar.divider(); st.sidebar.caption('NASA POWER • 2016–2025\n\nFAO-56 Penman–Monteith')
st.markdown(f'<div class="hero"><h1>TaniAir</h1><p>{page} · Perencanaan kebutuhan air tanaman berbasis agroklimat</p></div>',unsafe_allow_html=True)
def fig_style(fig):
    fig.update_layout(template='plotly_white',margin=dict(l=15,r=15,t=35,b=15),legend=dict(orientation='h',y=-0.22),font=dict(family='Inter'),colorway=['#34785d','#5b9bd5','#c97b46']); return fig

def monthly_chart():
    f=go.Figure(); f.add_bar(x=monthly.index,y=monthly.hujan,name='Curah hujan',marker_color='#659fc1'); f.add_scatter(x=monthly.index,y=monthly.et0,name='ET₀',mode='lines+markers',line=dict(color='#34785d',width=3)); f.update_yaxes(title='mm/bulan'); st.plotly_chart(fig_style(f),use_container_width=True)

if page=='Beranda':
    st.subheader('Perencanaan irigasi yang berbasis data')
    st.write('TaniAir memperkirakan kebutuhan penyiraman per tanaman dan per lahan dengan mempertimbangkan cuaca, fase pertumbuhan, hujan efektif dan metode irigasi.')
    a,b,d,e=st.columns(4); a.metric('Data harian',f'{len(c):,}'); b.metric('Komoditas',len(m.TANAMAN)); d.metric('ET₀ rata-rata',f'{c.et0.mean():.2f} mm/hari'); e.metric('Oldeman (indikatif)',old)
    st.subheader('Pola agroklimat bulanan'); monthly_chart(); st.info('Mulai simulasi melalui menu Kalkulator irigasi di sebelah kiri. Data cuaca sudah tersedia, tidak perlu mengunggah ulang.')
elif page=='Agroklimat':
    st.caption(f"Koordinat grid: {meta['lintang']}°, {meta['bujur']}° · Elevasi grid {meta['elevasi']:.2f} m")
    a,b,d=st.columns(3); a.metric('Hujan tahunan rata-rata',f'{monthly.hujan.sum():,.0f} mm'); b.metric('ET₀ tahunan rata-rata',f'{monthly.et0.sum():,.0f} mm'); d.metric('Oldeman (indikatif)',old, f'{wet} bulan basah / {dry} kering',delta_color='off')
    monthly_chart(); st.dataframe(monthly.round(2),use_container_width=True)
    var=st.selectbox('Variabel cuaca',['t_rata','rh','rs','angin','hujan','et0'],format_func=lambda x:{'t_rata':'Suhu (°C)','rh':'Kelembapan (%)','rs':'Radiasi (MJ/m²/hari)','angin':'Angin (m/s)','hujan':'Hujan (mm/hari)','et0':'ET₀ (mm/hari)'}[x]); st.plotly_chart(fig_style(px.line(c.reset_index(),x='tanggal',y=var)),use_container_width=True)
elif page=='Database tanaman':
    rows=[]
    for n,t in m.TANAMAN.items():
        rows.append({'Tanaman':n,'Kc awal / tengah / akhir':' / '.join(map(str,t['kc'])),'Durasi 4 fase (hari)':' / '.join(map(str,t['fase'])),'Siklus (hari)':m.lama_siklus(n),'Jarak (cm)':f"{t['baris_cm']} × {t['tanam_cm']}",'Dasar Kc':t['dasar_kc'],'Status durasi':t['status_durasi'],'Akar (m)':t['zr_m'],'p':t['p']})
    st.dataframe(pd.DataFrame(rows),hide_index=True,use_container_width=True)
    f=go.Figure()
    for n in m.TANAMAN:
        h=np.arange(1,m.lama_siklus(n)+1); f.add_scatter(x=h,y=m.kc_harian(n,h),name=n)
    f.update_xaxes(title='Hari setelah tanam'); f.update_yaxes(title='Kc'); st.plotly_chart(fig_style(f),use_container_width=True); st.warning('Parameter asumsi dan adaptasi belum divalidasi di Jatinangor.')
elif page=='Metodologi':
    st.subheader('Metode perhitungan FAO-56'); st.latex(r'ET_c=ET_0\times K_c'); st.latex(r'P_e=P\times f_h'); st.latex(r'I_{kering}=ET_c/E_a'); st.latex(r'I_{net}=\frac{\max(0,\sum ET_c-\sum P_e)}{n_h E_a}'); st.write('Penman–Monteith menggunakan suhu, kelembapan, angin dan radiasi. Hujan efektif dijumlahkan per minggu; surplus tidak diteruskan ke minggu berikutnya.'); st.latex(r'N=\left\lfloor\frac{A f_A}{s_b s_t}\right\rfloor'); st.latex(r'RAW=p\times AW\times Z_r'); st.latex(r'V_{tanaman}=I\times s_b\times s_t'); st.write('1 mm = 1 L/m². Interval menggunakan pembulatan ke bawah RAW/ETc rata-rata, minimum 1 hari. Volume per siram = interval × takaran hari kering.'); st.warning('Model perencanaan, bukan prakiraan cuaca aktual. Kedalaman akar tetap; penyimpanan hujan mingguan tidak dibatasi kapasitas tanah secara eksplisit; Kc belum dikoreksi terhadap iklim lokal. Oldeman hanya informasi indikatif.')
else:
    st.subheader('Atur skenario budidaya')
    with st.form('simulasi'):
        a,b,d=st.columns(3)
        with a:
            nama=st.selectbox('Komoditas',list(m.TANAMAN)); tgl=st.date_input('Tanggal tanam',dt.date.today()); luas=st.number_input('Luas lahan',min_value=0.01,value=1000.0); satuan=st.radio('Satuan',['m²','hektar'],horizontal=True)
        with b:
            fraksi=st.slider('Fraksi lahan efektif (%)',50,100,100,5)/100; irigasi=st.selectbox('Metode irigasi',list(m.EFISIENSI)); tekstur=st.selectbox('Tekstur tanah',list(m.TEKSTUR_TANAH),index=2)
        with d:
            tahun=st.selectbox('Skenario cuaca',[None]+sorted(set(c.index.year)),format_func=lambda x:'Rata-rata klimatologi' if x is None else f'Cuaca asli {x}'); faktor=st.slider('Faktor hujan efektif',0.0,1.0,0.8,0.05); st.caption('Cabai, tomat dan pakcoy: tanggal tanam adalah tanggal pindah tanam.')
        go_btn=st.form_submit_button('Hitung kebutuhan air',type='primary')
    if go_btn:
        st.session_state['hasil_input']=(nama,tgl,luas,satuan,fraksi,irigasi,tekstur,tahun,faktor)
    if 'hasil_input' not in st.session_state: st.info('Isi parameter dan tekan Hitung kebutuhan air.'); st.stop()
    nama,tgl,luas,satuan,fraksi,irigasi,tekstur,tahun,faktor=st.session_state['hasil_input']
    lahan=m.buat_lahan(nama,luas*(10000 if satuan=='hektar' else 1),irigasi,tekstur,fraksi); n=lahan['n_tan']
    if n<1: st.error('Lahan terlalu kecil untuk jarak tanam.'); st.stop()
    w=m.simulasi_siklus(nama,tgl,tahun,faktor)
    if w is None: st.error('Data cuaca tahun tersebut tidak mencakup satu siklus. Pilih tahun lain atau klimatologi.'); st.stop()
    fs=m.tabel_periode(w,nama,lahan,'fase'); mg=m.tabel_periode(w,nama,lahan,'minggu'); tot=m.total_siklus(w,nama,lahan); L=len(w)
    st.subheader(f'Hasil simulasi · {nama}'); st.caption(f'{m.fmt_tgl(w.index[0])} – {m.fmt_tgl(w.index[-1])} | {irigasi} | {tekstur} | faktor hujan {faktor:.2f} | {tahun or "klimatologi"}')
    a,b,d,e=st.columns(4); a.metric('Populasi',f'{n:,}'); b.metric('Siklus',f'{L} hari'); d.metric('Total net hujan',f'{tot["m3_lahan"]:,.2f} m³'); e.metric('Minggu perlu siram',f'{tot["minggu_siram"]}/{tot["minggu_total"]}')
    a,b,d=st.columns(3); a.metric('Puncak hari kering',f'{mg.L_tan_kering.max():.2f} L/tan/hari'); b.metric('Rata-rata net hujan',f'{tot["L_tan"]/L:.2f} L/tan/hari'); d.metric('Total tanpa hujan',f'{tot["m3_lahan_kering"]:,.2f} m³')
    if tot['minggu_siram']==0: st.info('Hujan efektif mencukupi dalam model mingguan ini. Tetap gunakan takaran hari kering jika terjadi jeda hujan.')
    f=px.line(w,x='hst',y='kc',title='Kurva Kc'); f.update_xaxes(title='HST'); st.plotly_chart(fig_style(f),use_container_width=True)
    f=go.Figure(); f.add_bar(x=(mg.hst_awal+mg.hst_akhir)/2,y=mg.L_tan_net,width=mg.hari*.9,name='Rata-rata net hujan',marker_color='#5b9bd5'); f.add_scatter(x=w.hst,y=w.etc/lahan['ea']*m.luas_per_tanaman_m2(nama),name='Hari kering',line=dict(color='#c97b46')); f.update_xaxes(title='HST'); f.update_yaxes(title='L/tanaman/hari'); st.plotly_chart(fig_style(f),use_container_width=True)
    t1,t2,t3=st.tabs(['Per fase','Per minggu','Variasi historis'])
    with t1: st.dataframe(m.tampil_per_tanaman(fs,tot),use_container_width=True); st.dataframe(m.tampil_per_lahan(fs,tot),use_container_width=True)
    with t2: st.dataframe(m.tampil_per_tanaman(mg),use_container_width=True); st.dataframe(m.tampil_per_lahan(mg),use_container_width=True)
    with t3:
        sk=m.skenario_semua_tahun(nama,tgl,faktor,lahan); st.dataframe(sk,use_container_width=True)
        if not sk.empty: st.plotly_chart(fig_style(px.bar(sk.reset_index(),x='Tahun cuaca',y='Air siram (m³/lahan)')),use_container_width=True)
    h=w.copy(); h['siram_hari_kering_L_per_tanaman']=h.etc/lahan['ea']*m.luas_per_tanaman_m2(nama); h['siram_net_hujan_L_per_tanaman']=h.minggu.map(mg.L_tan_net); h['siram_hari_kering_L_lahan']=h.siram_hari_kering_L_per_tanaman*n; h['siram_net_hujan_L_lahan']=h.siram_net_hujan_L_per_tanaman*n
    st.download_button('Unduh hasil harian (CSV)',h.round(4).to_csv().encode('utf-8-sig'),file_name='hasil_taniair.csv',mime='text/csv')
    st.caption('Interval dan volume per siram adalah perkiraan hari kering; bukan jadwal otomatis berbasis sensor.')
