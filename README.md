# TaniAir
Aplikasi perencanaan irigasi Jatinangor, berdasarkan program Colab asli dan 10 CSV NASA POWER 2016–2025.

## Lokal
Python 3.11/3.12. Buka folder ini di terminal, jalankan `python -m pip install -r requirements.txt`, lalu `python -m streamlit run app.py`.

## Publikasi
1. Buat repository publik di https://github.com/new (nama contoh taniair).
2. Ekstrak ZIP. Upload ISI folder TaniAir ke root repository, termasuk folder data dan .streamlit, bukan ZIP. Pastikan app.py, model.py, requirements.txt terlihat di root.
3. Buka https://share.streamlit.io/ dan masuk menggunakan GitHub.
4. Buat aplikasi dari repository tersebut, branch main, main file path app.py.
5. Pilih nama URL yang tersedia dan Deploy. Salin URL yang ditampilkan setelah berhasil.

## Catatan
Model.py mempertahankan fungsi numerik asli. Data cuaca historis bukan prakiraan. Parameter asumsi/adaptasi belum divalidasi lokal. Surplus hujan mingguan tidak diteruskan. UI tidak memerlukan Google Colab. Tidak memerlukan API key.
