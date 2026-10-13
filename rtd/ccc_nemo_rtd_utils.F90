module ccc_nemo_rtd_utils
      implicit none
      private
      public avg_2d, moc, noleap_days

contains

      !=========================================================
      ! Weighted average of 2d array
      !=========================================================
      SUBROUTINE avg_2d(a, weight, imt, jmt, a_mean, ss)
            implicit none
            integer imt, jmt, i, j
            real a(imt,jmt), weight(imt,jmt)
            real a_mean, ss, s1
            s1=0.
            ss=0.
            do i=1,imt
                do j=1,jmt
                    ss = ss + weight(i,j)
                    s1 = s1 + a(i,j) * weight(i,j)
                enddo
            enddo

            a_mean = 0.
            if (ss.ne.0.) then
                a_mean = s1/ss
            endif

            return
      END SUBROUTINE avg_2d

      !=========================================================
      ! Global meridional overturning (Sv) (true zonal mean only south of 20N)  
      !=========================================================
      SUBROUTINE moc(mask, v, imt, jmt, km, over_psi)
            implicit none
            integer imt, jmt, km   ! dimensions of v and mask
            integer i, j, k        ! local vars for looping
            REAL, DIMENSION(imt, jmt) :: mask   ! mask; include v where mask > 0.5
            REAL, DIMENSION(imt, jmt, km) :: v  ! volume flux [m3 s-1]
            REAL, DIMENSION(jmt, km) :: over_tran, over_psi  ! transport, overturning streamfunction [Sv]
            REAL s

            ! Definite integral of v over i, and convert to Sv
            do k = 1, km
                do j = 1, jmt
                    s=0.
                    do i = 1, imt
                      if (mask(i,j).gt.0.5) then  ! Apply 2D mask
                        s = s + v(i, j, k)
                      endif  
                    enddo
                    over_tran(j, k) = s * 1.e-6
                enddo
            enddo

            ! Indefinite integral of -over_tran from bottom up
            do j = 1, jmt
                over_psi(j,km) = -over_tran(j,km)
            enddo
            do k = km-1, 1, -1
                do j = 1, jmt
                    over_psi(j,k) = over_psi(j, k + 1) - over_tran(j,k)
                enddo
            enddo

            return
      END SUBROUTINE moc

      SUBROUTINE noleap_days(year, mon, day, days_elapsed)
      !    Given a year, mon, day, returns the number of days elapsed
      !    since 01-01-0000 (using a noleap/365_day calendar)
          IMPLICIT NONE
          INTEGER, INTENT(IN)  :: year, mon, day
          INTEGER, INTENT(OUT) :: days_elapsed
          INTEGER              :: doy, dpy, mmon, myear

          ! Adjust if mon > 12. This is a potential here. No correction
          ! for days being off. Im assuming day will mostly be 1 anyway.

          IF (mon > 12) THEN
              myear = year + mon/12
              mmon = MOD(mon, 12)
          ELSE
             myear = year
             mmon = mon
          ENDIF

          ! In a given (noleap) year, compute the day of year    
          ! http://www.davidgsimpson.com/software/greg2doy_f90.txt
          !
          doy = ((275*mmon)/9) - ((mmon+9)/6) + day - 30

          ! Compute the number of days in the preceeding years
          dpy = 365 * myear

          ! Tally for the final result
          days_elapsed = dpy + doy
          return
      END SUBROUTINE noleap_days


end module ccc_nemo_rtd_utils
