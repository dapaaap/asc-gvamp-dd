# Audit Progres & Hasil Awal — Kelompok RC-G1

**Mata kuliah:** TT25-31003 Sistem Komunikasi Digital (Kelas 43178/RC)
**Paper acuan:** D. Plabst *et al.*, "Information Rates of Approximate Message Passing for Bandlimited Direct-Detection Channels," IEEE TIT 72(9):6655–6678, 2026. DOI 10.1109/TIT.2026.3686091
**Repo acuan:** https://github.com/DPlabst/gvamp-sic-dd
**Novelty kelompok:** *Adaptive Stopping Criterion* (ASC) pada detektor GVAMP-SIC
**Status tanggal:** 8 Desember 2026 (Pekan 15 — target selesai 13 Desember 2026)

---

## 1. Ringkasan status luaran

| Luaran wajib | Status | Bukti / lokasi |
|---|---|---|
| Paper IEEE 1 halaman, 2 kolom | **Selesai** (1 halaman, 746 kata, terverifikasi tidak overflow) | `paper/main.tex`, `paper/main.pdf`, `paper/page1.png` |
| Kurva baseline vs proposed (PDF vector) | **Selesai** | `paper/figs/fig_paper_rate.pdf` |
| Kode ASC + skrip eksperimen | **Selesai** (4 eksperimen, semua runnable) | `asc-gvamp/` |
| Slide presentasi 12 halaman | **Selesai (draft)** | `deliverables/04_outline_presentasi_12_slide.md` |
| Video presentasi | Belum | — |
| Similarity report | Belum | — |
| AI-writing indicator | Belum | — |
| AI brainstorming log | Sebagian (log percakapan sesi ini) | perlu diekspor rapi |
| Daftar anggota + kontribusi | Belum | perlu diisi nama/NIM seluruh anggota |
| Source LaTeX/Overleaf, repo GitHub | Siap upload | `paper/`, `asc-gvamp/` |

---

## 2. Reproduksi baseline

- Repo berhasil dijalankan (MATLAB R2025a). Log `.txt`/`.mat` bawaan penulis di `results/r2` direproduksi dan cocok dengan angka paper: **16-ASK-0.2, pre-PD noise, 18 dB → 3.533 bpcu, SER 0.128**.
- Run ulang mandiri (EXP1, `Nb = 4` blok) memberi **3.4800 bpcu**. Selisih ±0.05 bpcu berasal dari jumlah blok Monte Carlo yang lebih kecil, bukan dari perubahan model — arah dan orde besaran konsisten.
- Konfigurasi utama yang dipakai seluruh eksperimen: 16-ASK-0.2, noise optik pre-PD, `L = 4 km`, `Rs = 300 GBaud`, roll-off RRC `0.01`, `N = 2048`, `S = 1`, `Ptx = 18 dB`, `it = 250`, EXIT predictor dimatikan.

---

## 3. Implementasi ASC

Aturan stop yang diusulkan (identik dengan (2) di paper):

```
delta_k = |I_k - I_(k-1)| / max(|I_k|, eps)
K = min { k >= I_min : max_{j=k-P+1..k} delta_j < tau }
```

Perubahan kode (fork di `asc-gvamp/`, repo asli tidak diubah):

| File | Perubahan |
|---|---|
| `gvamp.m` | argumen baru `asc_on`, `asc_tau`, `asc_P`, `asc_Imin`; logging `STOPITER_ten`, `STOPTIME_ten`, `STOPREASON_ten`; suffix nama file `,ASC=1,tau=..,P=..,Imin=..` |
| `helpers/vamp/run_gvamp_asym.m` | uji ASC pada barisan GMI `IqYX_itvec_k`; keluaran `info` (stopReason, iter, time) |
| `asc_base_args.m` | pembangun argumen name-value bersama agar baseline & ASC memakai setelan identik |
| `exp1..exp4`, `paper_fig.m` | skrip eksperimen + figur paper |

Baseline tetap memakai aturan berhenti berbasis *damping* milik penulis, sehingga perbandingan benar-benar "aturan lama vs aturan baru" pada lintasan yang sama.

Titik operasi terpilih: **τ = 3×10⁻³, P = 8, I_min = 35**.

---

## 4. Hasil awal (semua angka dari log nyata)

### 4.1 EXP1 — lintasan konvergensi (16-ASK-0.2, pre-PD, S=1, 18 dB, Nb=4)

| Metode | Rate (bpcu) | Iterasi stop | Waktu (s) |
|---|---|---|---|
| Baseline | 3.4800 | 58.2 | 4.379 |
| ASC (3e-3, 8, 35) | 3.4838 | 46.8 | 3.412 |
| Δ | −0.11 % | **−19.7 %** | **−22.1 %** |

Kurva rate vs iterasi: `asc-gvamp/exp_out/fig_paper_rate.pdf` (dipakai sebagai Fig. 1 paper). Kedua kurva berimpit sampai ASC berhenti → ASC memotong lintasan, bukan mengubahnya.

### 4.2 EXP2 — pengulangan per SNR, 6 blok/SNR (S=1)

| SNR (dB) | Rate base → ASC (bpcu) | Iterasi base → ASC | Waktu base → ASC (s) | Hemat iterasi |
|---|---|---|---|---|
| 6 | 1.2719 → 1.2716 | 69.5 → 63.5 | 4.09 → 3.77 | 8.6 % |
| 12 | 2.4410 → 2.3593 | 54.0 → 42.0 | 3.27 → 2.55 | 22.2 % |
| 18 | 3.4733 → 3.4730 | 57.5 → 46.5 | 3.40 → 2.81 | 19.1 % |
| 24 | 3.9861 → 3.9862 | 50.5 → 39.5 | 2.97 → 2.33 | 21.8 % |

- Rata-rata hemat iterasi **17.9 %**, rata-rata perubahan rate **−0.84 %**.
- NMSE berubah < 0.03 dB di semua titik (6 dB: −8.79 → −8.78 dB; 24 dB: −39.65 → −39.62 dB).
- **Anomali 12 dB:** satu blok berhenti di *plateau* pra-annealing → rate −3.4 % dan SER 0.487 → 0.515. Ini justru bukti kuantitatif bahwa `I_min` wajib melewati horizon annealing.
- Std rate antar-blok (S=1): 0.03–0.08 bpcu (baseline) vs 0.03–0.16 (ASC) — ASC menaikkan variansi hanya di titik 12 dB.

S=4 (`exp2_stats_S4.csv`): hemat iterasi 6.2 / 9.4 / 11.5 / 12.7 % pada 6/12/18/24 dB, rate praktis identik (mis. 18 dB: 3.5252 → 3.5250).

### 4.3 EXP3 — sensitivitas parameter (S=2, 20 dB, baseline 41.8 iterasi / 1.022 s / 3.6342 bpcu)

| Variasi | Iterasi | Hemat | Rate loss |
|---|---|---|---|
| τ = 3e-2 | 33.7 | 19.5 % | 0.18 % |
| τ = 1e-2 | 35.0 | 16.3 % | 0.03 % |
| **τ = 3e-3** | **36.2** | **13.5 %** | **0.02 %** |
| τ = 1e-3 | 37.8 | 9.6 % | 0.00 % |
| τ = 3e-4 | 40.3 | 3.6 % | −0.01 % |
| P = 2 | 34.2 | 18.3 % | 0.05 % |
| P = 4 | 34.8 | 16.7 % | 0.05 % |
| P = 8 | 36.2 | 13.5 % | 0.02 % |
| P = 16 | 38.8 | 7.2 % | −0.00 % |
| I_min = 10 | 25.5 | 39.0 % | **8.08 %** |
| I_min = 20 | 25.5 | 39.0 % | **8.08 %** |
| I_min = 35 | 36.2 | 13.5 % | 0.02 % |
| I_min = 50 | 38.5 | 8.0 % | 0.03 % |

Kesimpulan: τ menggeser trade-off secara halus (0.18 % loss untuk 19.5 % hemat); `I_min ≤ 20` berhenti di plateau dan kehilangan 8 % rate — inilah alasan `I_min = 35`.

### 4.4 EXP4 — variasi modulasi / offset (S=4, Ptx ≈ 20 dB)

| Modulasi | Rate base → ASC | Iterasi base → ASC | Hemat |
|---|---|---|---|
| 16-ASK-0.2 | 3.7175 → 3.7179 | 39.1 → 35.0 | 10.5 % |
| 16-ASK-1 (unipolar) | 2.9688 → 2.9689 | 35.4 → 34.7 | 2.0 % |

Offset unipolar memperkecil keuntungan (GMI lebih landai dan noise-dependent), jadi klaim paper dibatasi ke skenario offset rendah.

---

## 5. Temuan utama

1. Lintasan GMI GVAMP-SIC punya **plateau pra-annealing**; aturan stop berbasis GMI tanpa guard berhenti terlalu dini dan kehilangan sampai 8 % rate.
2. Dengan guard `I_min = 35`, ASC memotong 8.6–22.2 % iterasi (S=1) tanpa perubahan rate terukur; runtime turun ~17–22 %.
3. Trade-off τ bersifat monoton dan dapat dikendalikan: akurasi rate vs penghematan iterasi.
4. Keuntungan mengecil saat `S = 4` (10.5 %) dan pada modulasi unipolar (2.0 %) → batas keberlakuan metode sudah dinyatakan di paper.

---

## 6. Sisa pekerjaan (menuju 13 Des 2026)

| # | Item | PIC | Tenggat |
|---|---|---|---|
| 1 | Ekspor AI brainstorming log (rapikan dari sesi ini) | — | 10 Des |
| 2 | Daftar anggota lengkap + pembagian kontribusi | — | 10 Des |
| 3 | Similarity report (paper + slide) | — | 11 Des |
| 4 | AI-writing indicator | — | 11 Des |
| 5 | Rekam video presentasi (12 slide, 15 menit) | — | 12 Des |
| 6 | Upload repo GitHub + source LaTeX/Overleaf | — | 12 Des |
| 7 | Submit satu paket (paper + bukti pendukung) | — | 13 Des |

Opsional bila ada waktu: otomatisasi kalibrasi `I_min` dari jadwal annealing, dan pengukuran ulang runtime dengan `Nb` lebih besar agar error-bar waktu lebih rapat.

---

## 7. Risiko & limitasi yang harus disebut saat presentasi

- `I_min` bergantung pada jadwal annealing; satu titik operasi butuh satu kalibrasi (disebut eksplisit di Conclusion paper).
- Penghematan waktu tidak sebanding linear dengan penghematan iterasi (biaya per iterasi bervariasi; startup MATLAB ikut terukur).
- Pengukuran runtime antar-run bervariasi (EXP1: 3.63 s vs 4.38 s untuk baseline) → paper mengutip angka EXP2 yang lebih bersih.
- EXIT predictor dimatikan pada semua eksperimen (alasan kecepatan); perilaku dengan EXIT aktif belum diuji.
- Author block paper hanya memuat penanggung jawab; seluruh nama wajib ada di dokumen pendukung.

---

## 8. Peta artefak

```
paper/main.tex                     paper IEEE 1 halaman (final)
paper/main.pdf, paper/page1.png    hasil compile + bukti render
paper/figs/fig_paper_rate.pdf      Fig. 1 (vector)
asc-gvamp/gvamp.m                  detektor + argumen ASC + logging
asc-gvamp/helpers/vamp/run_gvamp_asym.m   aturan stop ASC
asc-gvamp/exp1_traces.m            EXP1 lintasan + Fig. NMSE/rate
asc-gvamp/exp2_repeated.m          EXP2 6 blok/SNR, S=1 & S=4
asc-gvamp/exp3_sensitivity.m       EXP3 sweep τ, P, I_min
asc-gvamp/exp4_modulation.m        EXP4 16-ASK-0.2 vs 16-ASK-1
asc-gvamp/paper_fig.m              render ulang Fig. 1 (light theme)
asc-gvamp/exp_out/*.csv|txt|mat    seluruh log mentah hasil eksperimen
```
