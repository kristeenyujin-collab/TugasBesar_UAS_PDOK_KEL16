program pemodelan_hujan_salinitas_lanjut
    implicit none

    ! 1. PARAMETER ACUAN OSEANOGRAFI & MODEL FISIS
    real, parameter :: sal_clim  = 32.72   ! Salinitas klimatologi rata-rata data (PSU)
    real, parameter :: sal_p10   = 31.95   ! Ambang batas persentil-10 pengenceran (PSU)
    real, parameter :: mld_h     = 20.00   ! Ketebalan Mixed Layer Depth (meter)
    real, parameter :: evap_hari = 4.20    ! Laju evaporasi rata-rata tropis (mm/hari)
    real, parameter :: tau_rel   = 6.67    ! Skala waktu relaksasi pencampuran (hari)
    integer, parameter :: ncols  = 7       ! 7 hari per minggu
    integer, parameter :: max_lag = 5      ! Uji jeda waktu 0 sampai 5 hari

    ! 2. VARIABEL UTAMA & STATISTIK
    integer :: n_days, nrows, status
    integer :: i, j, k, lag, n_valid, best_lag
    real :: max_hujan, sum_hujan, mean_hujan
    real :: max_sal, min_sal, sum_sal, mean_sal
    real :: sum_xy, sum_x2, sum_y2, r_lag, best_r
    real :: sum_sq_err, rmse_model, delta_s

    ! 3. VARIABEL DETEKSI EVENT PENGENCERAN
    integer :: durasi, events, d_min, win_fresh, win_recov
    integer :: max_durasi, max_event_id
    real :: ds10, anomaly_max, mult, min_s_event
    real :: imax, imean, ikum, r_fresh, r_recov
    character(len=10) :: tgl_mulai, tgl_puncak, tgl_selesai
    character(len=10) :: max_tgl_mulai, max_tgl_selesai

    ! 4. ARRAY 1D & MATRIKS 2D
    character(len=10), dimension(400) :: tgl_1d
    real, dimension(400) :: hujan_1d, sal_obs_1d, sal_mod_1d
    real, dimension(60, 7) :: matriks_sal, matriks_anomali

    ds10 = sal_clim - sal_p10

    ! TAHAP 1: BACA DATA DARI FILE EKSTERNAL
    open(unit=10, file='data_hujan_salinitas.txt', status='old', action='read')
    n_days = 0
    do
        read(10, *, iostat=status)
        if (status /= 0) exit
        n_days = n_days + 1
    end do
    rewind(10)

    do k = 1, n_days
        read(10, *) tgl_1d(k), hujan_1d(k), sal_obs_1d(k)
    end do
    close(10)

    ! TAHAP 2: SIMULASI NERACA GARAM (SALT BUDGET MODEL) & VALIDASI RMSE
    sal_mod_1d(1) = sal_obs_1d(1)
    sum_sq_err = (sal_mod_1d(1) - sal_obs_1d(1))**2

    do k = 2, n_days
        delta_s = -sal_mod_1d(k-1) * (((hujan_1d(k) - evap_hari) / 1000.0) / mld_h)
        sal_mod_1d(k) = sal_mod_1d(k-1) + delta_s - ((sal_mod_1d(k-1) - sal_clim) / tau_rel)
        sum_sq_err = sum_sq_err + (sal_mod_1d(k) - sal_obs_1d(k))**2
    end do
    rmse_model = sqrt(sum_sq_err / real(n_days))

    ! TAHAP 3: SUSUN MATRIKS 2D MINGGUAN & HITUNG STATISTIK DASAR
    nrows = n_days / ncols
    if (mod(n_days, ncols) /= 0) nrows = nrows + 1

    matriks_sal = -999.0
    matriks_anomali = -999.0
    max_hujan = hujan_1d(1)
    sum_hujan = 0.0
    max_sal = sal_obs_1d(1)
    min_sal = sal_obs_1d(1)
    sum_sal = 0.0

    k = 0
    do i = 1, nrows
        do j = 1, ncols
            k = k + 1
            if (k <= n_days) then
                matriks_sal(i, j) = sal_obs_1d(k)
                matriks_anomali(i, j) = sal_obs_1d(k) - sal_clim

                if (hujan_1d(k) > max_hujan) max_hujan = hujan_1d(k)
                sum_hujan = sum_hujan + hujan_1d(k)

                if (sal_obs_1d(k) > max_sal) max_sal = sal_obs_1d(k)
                if (sal_obs_1d(k) < min_sal) min_sal = sal_obs_1d(k)
                sum_sal = sum_sal + sal_obs_1d(k)
            end if
        end do
    end do
    mean_hujan = sum_hujan / real(n_days)
    mean_sal   = sum_sal / real(n_days)

    ! TAHAP 4: ANALISIS CROSS-CORRELATION TIME-LAG (LAG 0 - 5 HARI)
    open(unit=20, file='hasil_analisis_salinitas.txt', status='unknown', action='write')

    call cetak_header(6)
    call cetak_header(20)

    best_r = 1.0
    best_lag = 0

    do lag = 0, max_lag
        sum_hujan = 0.0
        sum_sal = 0.0
        sum_xy = 0.0
        sum_x2 = 0.0
        sum_y2 = 0.0
        n_valid = n_days - lag

        do k = 1, n_valid
            sum_hujan = sum_hujan + hujan_1d(k)
            sum_sal   = sum_sal + sal_obs_1d(k + lag)
            sum_xy    = sum_xy + (hujan_1d(k) * sal_obs_1d(k + lag))
            sum_x2    = sum_x2 + (hujan_1d(k)**2)
            sum_y2    = sum_y2 + (sal_obs_1d(k + lag)**2)
        end do

        r_lag = (real(n_valid)*sum_xy - sum_hujan*sum_sal) / &
                sqrt((real(n_valid)*sum_x2 - sum_hujan**2) * &
                     (real(n_valid)*sum_y2 - sum_sal**2))

        if (r_lag < best_r) then
            best_r = r_lag
            best_lag = lag
        end if

        write(*, '(1X, A, I2, A, F8.4)')  "Lag ", lag, " hari  -> Korelasi (r) = ", r_lag
        write(20, '(1X, A, I2, A, F8.4)') "Lag ", lag, " hari  -> Korelasi (r) = ", r_lag
    end do

    write(*, '(1X, A, I2, A, F8.4, A)')  ">> Respon Dominan pada Lag-", best_lag, " hari (r = ", best_r, ")"
    write(20, '(1X, A, I2, A, F8.4, A)') ">> Respon Dominan pada Lag-", best_lag, " hari (r = ", best_r, ")"

    ! TAHAP 5: DETEKSI MARINE FRESHENING EVENTS
    write(*, '(1X, 88("-"))')
    write(20, '(1X, 88("-"))')
    write(*, '(1X, A)') "[3. RINCIAN PERISTIWA PENGENCERAN EKSTREM (SALINITAS < 31.95 PSU, >= 3 HARI)]"
    write(20, '(1X, A)') "[3. RINCIAN PERISTIWA PENGENCERAN EKSTREM (SALINITAS < 31.95 PSU, >= 3 HARI)]"
    write(*, '(1X, 88("-"))')
    write(20, '(1X, 88("-"))')

    durasi = 0
    events = 0
    max_durasi = 0
    max_event_id = 0
    max_tgl_mulai = "-"
    max_tgl_selesai = "-"

    do k = 1, n_days
        if (sal_obs_1d(k) < sal_p10) then
            durasi = durasi + 1
            if (durasi == 1) then
                tgl_mulai   = tgl_1d(k)
                imax        = abs(sal_obs_1d(k) - sal_clim)
                d_min       = 1
                tgl_puncak  = tgl_1d(k)
                min_s_event = sal_obs_1d(k)
                ikum        = 0.0
            end if

            ikum = ikum + abs(sal_obs_1d(k) - sal_clim)

            if (abs(sal_obs_1d(k) - sal_clim) > imax) then
                imax        = abs(sal_obs_1d(k) - sal_clim)
                d_min       = durasi
                tgl_puncak  = tgl_1d(k)
                min_s_event = sal_obs_1d(k)
            end if
            tgl_selesai = tgl_1d(k)
        end if

        if ((sal_obs_1d(k) >= sal_p10 .or. k == n_days) .and. durasi >= 3) then
            events      = events + 1
            imean       = ikum / real(durasi)
            anomaly_max = sal_p10 - min_s_event
            win_fresh   = d_min - 1
            win_recov   = durasi - d_min

            if (durasi > max_durasi) then
                max_durasi      = durasi
                max_event_id    = events
                max_tgl_mulai   = tgl_mulai
                max_tgl_selesai = tgl_selesai
            end if

            if (win_fresh > 0) then
                r_fresh = anomaly_max / real(win_fresh)
            else
                r_fresh = anomaly_max
            end if

            if (win_recov > 0) then
                r_recov = anomaly_max / real(win_recov)
            else
                r_recov = anomaly_max
            end if

            mult = imax / ds10

            call cetak_event(6)
            call cetak_event(20)
            durasi = 0
        else if (sal_obs_1d(k) >= sal_p10) then
            durasi = 0
        end if
    end do

    ! TAHAP 6: CETAK KESIMPULAN OTOMATIS KE LAYAR & FILE OUTPUT
    call cetak_kesimpulan(6)
    call cetak_kesimpulan(20)

    write(*, '(1X, A)') "File output berhasil disimpan ke: hasil_analisis_salinitas.txt"

    close(20)

contains

    subroutine cetak_header(u)
        integer, intent(in) :: u
        write(u, '(1X, 88("="))')
        write(u, '(1X, A)') "  PENGARUH CURAH HUJAN TERHADAP SALINITAS DAN PEMODELAN NERACA GARAM"
        write(u, '(1X, A)') "                  SERTA DETEKSI PENGENCERAN AIR LAUT"
        write(u, '(1X, 88("="))')
        write(u, '(1X, A30, I6, A)')   "Total Data Harian           : ", n_days, " hari"
        write(u, '(1X, A30, F8.2, A)') "Salinitas Klimatologi       : ", sal_clim, " PSU"
        write(u, '(1X, A30, F8.2, A)') "Ambang Pengenceran (P10)    : ", sal_p10, " PSU"
        write(u, '(1X, A30, F8.2, A)') "Curah Hujan Maksimum        : ", max_hujan, " mm/hari"
        write(u, '(1X, A30, F8.2, A)') "Salinitas Minimum Observasi : ", min_sal, " PSU"
        write(u, '(1X, A30, F8.2, A)') "Salinitas Rata-rata         : ", mean_sal, " PSU"
        write(u, '(1X, A30, F8.4, A)') "Validasi Model MLD (RMSE)   : ", rmse_model, " PSU"
        write(u, *)
        write(u, '(1X, 88("-"))')
        write(u, '(1X, A)') "[1. MATRIKS ANOMALI SALINITAS MINGGUAN (PSU)]"
        write(u, '(1X, 88("-"))')
        write(u, '(1X, A6, 7A9)') "Minggu", "Hari-1", "Hari-2", "Hari-3", "Hari-4", "Hari-5", "Hari-6", "Hari-7"
        write(u, '(1X, 88("-"))')
        do i = 1, nrows
            write(u, '(1X, A2, I2, 2X, 7F9.2)') "M", i, (matriks_anomali(i, j), j = 1, ncols)
        end do
        write(u, *)
        write(u, '(1X, 88("-"))')
        write(u, '(1X, A)') "[2. ANALISIS TIME-LAG (CROSS-CORRELATION HUJAN VS SALINITAS)]"
        write(u, '(1X, 88("-"))')
    end subroutine cetak_header

    subroutine cetak_event(u)
        integer, intent(in) :: u
        character(len=35) :: kategori
        if (mult >= 1.0 .and. mult < 2.0) then
            kategori = "CATEGORY I - MODERATE"
        else if (mult >= 2.0 .and. mult < 3.0) then
            kategori = "CATEGORY II - STRONG"
        else if (mult >= 3.0 .and. mult < 4.0) then
            kategori = "CATEGORY III - SEVERE"
        else
            kategori = "CATEGORY IV - EXTREME"
        end if

        write(u, '(1X, A, I2, A)')           "=== EVENT PENGENCERAN KE-", events, " ==="
        write(u, '(1X, A29, A10, A, A10)')    "Periode                 : ", tgl_mulai, " s.d. ", tgl_selesai
        write(u, '(1X, A29, I4, A)')          "Durasi (D)              : ", durasi, " Hari"
        write(u, '(1X, A29, A10)')            "Tanggal Puncak          : ", tgl_puncak
        write(u, '(1X, A29, F8.2, A)')        "Salinitas Minimum       : ", min_s_event, " PSU"
        write(u, '(1X, A29, F8.2, A)')        "Intensitas Maksimum     : ", imax, " PSU"
        write(u, '(1X, A29, F8.2, A)')        "Intensitas Rata-rata    : ", imean, " PSU"
        write(u, '(1X, A29, F8.2, A)')        "Intensitas Kumulatif    : ", ikum, " PSU*hari"
        write(u, '(1X, A29, F8.4, A, I2, A)') "Rate of Freshening      : ", r_fresh, " PSU/hari (Win:", win_fresh, " hari)"
        write(u, '(1X, A29, F8.4, A, I2, A)') "Rate of Recovery        : ", r_recov, " PSU/hari (Win:", win_recov, " hari)"
        write(u, '(1X, A29, A, A, F5.2, A)')  "Kategori                : ", trim(kategori), " (", mult, "x)"
        write(u, *)
    end subroutine cetak_event

    subroutine cetak_kesimpulan(u)
        integer, intent(in) :: u
        write(u, '(1X, 88("-"))')
        write(u, '(1X, A)') "[4. KESIMPULAN OTOMATIS HASIL PEMODELAN & ANALISIS]"
        write(u, '(1X, 88("-"))')
        write(u, '(1X, A, I4, A)') "1. Total Kejadian Pengenceran : ", events, " Event Terdeteksi."
        if (events > 0) then
            write(u, '(1X, A, I2, A, A10, A, A10, A, I3, A)') &
                "2. Kejadian Terlama           : Event ke-", max_event_id, &
                " (", max_tgl_mulai, " s.d. ", max_tgl_selesai, ") selama ", max_durasi, " hari."
        else
            write(u, '(1X, A)') "2. Kejadian Terlama           : Tidak ada kejadian pengenceran persisten."
        end if
        write(u, '(1X, A, I2, A, F8.4, A)') &
            "3. Pengaruh Curah Hujan       : Korelasi negatif terkuat pada Lag-", best_lag, &
            " hari (r = ", best_r, ")."
        if (best_r < 0.0) then
            write(u, '(1X, A)') &
                "   Interpretasi Fisis         : Peningkatan curah hujan menurunkan salinitas permukaan laut."
        else
            write(u, '(1X, A)') &
                "   Interpretasi Fisis         : Variabilitas salinitas lebih dominan dipengaruhi adveksi arus."
        end if
        if (rmse_model < 0.50) then
            write(u, '(1X, A, F8.4, A)') &
                "4. Performa Model Neraca Garam: Akurat (RMSE = ", rmse_model, " PSU < 0.50 PSU)."
        else
            write(u, '(1X, A, F8.4, A)') &
                "4. Performa Model Neraca Garam: Cukup (RMSE = ", rmse_model, " PSU, dipengaruhi adveksi 3D)."
        end if
        write(u, '(1X, 88("="))')
    end subroutine cetak_kesimpulan

end program pemodelan_hujan_salinitas_lanjut
