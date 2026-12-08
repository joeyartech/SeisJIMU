!Liu, 2013, Geophysics, Globally optimal finite-difference schemes based on least squares
!Liu, 2014, GJI, Optimal staggered-grid finite-difference schemes based on least-squares for wave equation modelling

!================================!
! integer grid points: 0,1,2,3,4 !
!================================!

!!2nd-order derivative
!negative grid points (-1,-2,-3) should share the same coefs
real,parameter :: fd_ig_2nd_O4 = [-0.2552812E+1, 0.1369074E+1, -0.9266816E-1 ]
real,parameter :: fd_ig_2nd_O6 = [-0.2817830E+1, 0.1573661E+1, -0.1820268E+0, 0.1728053E-1 ]
real,parameter :: fd_ig_2nd_08 = [-0.2968111E+1, 0.1700010E+1, -0.2554615E+0, 0.4445392E-1, -0.4946851E-2 ]

!===================================!
! half grid points: 0.5,1.5,2.5,3.5 !
! his Table 6
!===================================!

!!1st-order derivative
!negative half grid points (-0.5,-1.5,-2.5,-3.5) should negate the coefs
real,parameter :: fd_hg_1st_O4 = [ 0.1129042E+1, -0.4301412E-1 ]
real,parameter :: fd_hg_1st_O6 = [ 0.1185991E+1, -0.7249965E-1, 0.6301572E-2 ]
real,parameter :: fd_hg_1st_08 = [ 0.1217990E+1, -0.9382142E-1, 0.1507536E-1, -0.1700324E-2 ]
