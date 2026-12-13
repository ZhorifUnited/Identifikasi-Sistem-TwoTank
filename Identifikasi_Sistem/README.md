# EAS Identifikasi Sistem: Linear vs Nonlinear pada Sistem Dua Tangki

Evaluasi Akhir Semester mata kuliah Identifikasi Sistem, Semester Ganjil 2026/2027
Ghozi Zhorif Althof (NRP 6009252002), Magister Teknik Fisika ITS

## Data

Dataset `twotankdata` bawaan System Identification Toolbox MATLAB: 3000 sampel, waktu cuplik 0,2 s.

- Masukan `u`: tegangan pompa yang mengisi tangki atas (V)
- Keluaran `y`: level cairan di tangki bawah (m)

Data dibagi tiga segmen berurutan:

| Segmen | Sampel | Kegunaan |
|---|---|---|
| Estimasi | 1 sampai 1000 | Estimasi parameter |
| Validasi | 1001 sampai 2000 | Pemilihan orde dan pembanding antarmodel |
| Uji | 2001 sampai 3000 | Penilaian akhir, tidak dipakai saat estimasi maupun pemilihan orde |

## Model

| Jenis | Model |
|---|---|
| Linear | ARX (orde dipilih dengan AIC), Output Error, ruang keadaan diskret |
| Nonlinear | NARX sigmoid network (fokus prediksi dan fokus simulasi), NARX wavelet network, Hammerstein dan Hammerstein-Wiener piecewise linear |

Semua model dinilai dengan FIT simulasi bebas: FIT = 100 (1 − ‖y − ŷ‖ / ‖y − ȳ‖) %.

## Hasil utama (MATLAB R2025b, System Identification Toolbox 25.2)

| Model | Jenis | Parameter bebas | FIT validasi (simulasi) | FIT uji (simulasi) |
|---|---|---|---|---|
| ARX [4 6 3] | Linear | 10 | 81,7% | 68,2% |
| OE [1 2 3] | Linear | 3 | 82,7% | 72,8% |
| Ruang keadaan orde 2 | Linear | 4 | 82,6% | 72,9% |
| NARX sigmoid, fokus prediksi | Nonlinear | 107 | 93,3% | 94,7% |
| NARX sigmoid, fokus simulasi | Nonlinear | 107 | 94,4% | 94,5% |
| NARX wavelet | Nonlinear | 107 | 87,2% | 90,6% |
| Hammerstein | Nonlinear | 24 | 75,0% | 74,4% |
| Hammerstein-Wiener | Nonlinear | 46 | 83,0% | 84,2% |

- Level tunak mengikuti y ≈ 0,00564·u² (hukum Torricelli), baik dari data maupun dari model NARX. Model linear memakai satu gain tetap dan menebak level negatif pada u = 1 V.
- Uji korelasi silang residual-masukan: model linear keluar batas 99% di 51 dari 51 lag, NARX di 0 dari 51 lag.
- Prediksi satu langkah menyesatkan: ARX 96,6% pada prediksi satu langkah, tetapi 68,2% pada simulasi data uji.

## Cara menjalankan

1. Buka MATLAB (disarankan R2021b ke atas) dengan System Identification Toolbox.
2. Pindah ke folder Identifikasi_Sistem.
3. Jalankan `Identifikasi_TwoTank.m`.

Waktu jalan sekitar beberapa menit. Semua keluaran tersimpan di folder `hasil/`:

| Berkas | Isi |
|---|---|
| `tabel_hasil.csv` | FIT estimasi, validasi (prediksi 1 langkah dan simulasi), uji, MSE, jumlah parameter |
| `model_*.txt` | Persamaan atau ringkasan setiap model |
| `G01_data.png` sampai `G09_linear_step_bode.png` | Gambar data, seleksi orde, perbandingan respons, residual, kurva tunak, nonlinearitas |
| `log_run.txt` | Catatan lengkap proses |
| `model_eas.mat` | Semua model hasil estimasi |

## Referensi

- Ljung, L., 1999. System Identification: Theory for the User, 2nd ed. Prentice Hall.
- MathWorks. Two Tank System: Single Input Single Output Nonlinear ARX and Hammerstein-Wiener Models. System Identification Toolbox documentation.
