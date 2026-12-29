!**********************************************************************************************************************************
! LICENSING
! Copyright (C) 2015-2016  National Renewable Energy Laboratory
!
!    This file is part of Ambient Wind and Array Effects model for FAST.Farm.
!
! Licensed under the Apache License, Version 2.0 (the "License");
! you may not use this file except in compliance with the License.
! You may obtain a copy of the License at
!
!     http://www.apache.org/licenses/LICENSE-2.0
!
! Unless required by applicable law or agreed to in writing, software
! distributed under the License is distributed on an "AS IS" BASIS,
! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
! See the License for the specific language governing permissions and
! limitations under the License.
!
!**********************************************************************************************************************************
!> VTK output routines for the AWAE module (wake-plane wireframes, structured
!! grid data files, and ParaView .vtk.series index files).
module AWAE_vtk

   use NWTC_Library
   use AWAE_Types
   use VTK
   use AWAE_IO, only: AMReXBoxLayout, DisWindVTKExt

#ifdef _OPENMP
   use OMP_LIB
#endif

   implicit none

   private

   public :: PlaneAxes
   public :: PlaneCorners
   public :: Write_Planes_WireFrame
   public :: Write_Planes_Data
   public :: Write_WakePlane_Data_File
   public :: Write_WakePlane_Series
   public :: WakePlaneWritten
   public :: Write_WireFrame_Series
   public :: Write_DisWind_Series
   public :: Write_NullPlane
   public :: AMReXBoxReadFlags
   public :: BoxWireframe
   public :: Write_AMReX_Boxes
   public :: ChunkWireframes
   public :: Write_WakeChunks
   public :: Write_Step_Series

contains

!> Construct the orthonormal in-plane basis (yhat, zhat) in the global
!! inertial frame for a wake plane with unit normal `xhat`. yhat is the
!! horizontal in-plane direction (no Z component); zhat = xhat x yhat.
!! If xhat is purely vertical, yhat falls back to the global Y axis.
subroutine PlaneAxes(xhat, yhat, zhat)
   real(ReKi), intent(in   ) :: xhat(3)
   real(ReKi), intent(  out) :: yhat(3)
   real(ReKi), intent(  out) :: zhat(3)
   real(ReKi)                :: ynorm

   yhat  = (/ -xhat(2), xhat(1), 0.0_ReKi /)
   ynorm = TwoNorm(yhat)
   if (ynorm > 0.0_ReKi) then
      yhat = yhat / ynorm
   else
      yhat = (/ 0.0_ReKi, 1.0_ReKi, 0.0_ReKi /)
   end if

   zhat(1) = xhat(2)*yhat(3) - xhat(3)*yhat(2)
   zhat(2) = xhat(3)*yhat(1) - xhat(1)*yhat(3)
   zhat(3) = xhat(1)*yhat(2) - xhat(2)*yhat(1)
end subroutine PlaneAxes


!> Compute the four corners of a single wake plane in the global inertial
!! frame from the plane normal `xhat`, the plane center `pc`, and the
!! in-plane half-extents `hy` (horizontal) and `hz` (vertical-ish).
!! Corners are returned counter-clockwise about +xhat.
subroutine PlaneCorners(xhat, pc, hy, hz, corners)
   real(ReKi), intent(in   ) :: xhat(3)         !< Plane normal (unit vector)
   real(ReKi), intent(in   ) :: pc(3)           !< Plane center, global frame
   real(ReKi), intent(in   ) :: hy              !< In-plane horizontal half-extent
   real(ReKi), intent(in   ) :: hz              !< In-plane vertical-ish half-extent
   real(ReKi), intent(  out) :: corners(3,4)    !< Four corner positions, global frame

   real(ReKi) :: yhat(3), zhat(3)

   call PlaneAxes(xhat, yhat, zhat)

   ! Four corners, ordered counter-clockwise about +xhat
   corners(:,1) = pc - hy*yhat - hz*zhat
   corners(:,2) = pc + hy*yhat - hz*zhat
   corners(:,3) = pc + hy*yhat + hz*zhat
   corners(:,4) = pc - hy*yhat + hz*zhat
end subroutine PlaneCorners


!> Write the four edges of every active wake plane for each turbine as a
!! wireframe to a per-turbine VTK polydata file.  One file is produced per
!! turbine per output step, named .T<nt>.WakePlanesWireFrame.<t>.vtk.
subroutine Write_Planes_WireFrame(p, u, t, Tstr)
   type(AWAE_ParameterType), intent(in) :: p      !< AWAE parameters
   type(AWAE_InputType),     intent(in) :: u      !< AWAE inputs
   real(DbKi),               intent(in) :: t      !< Current simulation time in seconds
   character(*),             intent(in) :: Tstr   !< Zero-padded time-step string for filenames

   integer(IntKi)              :: nt_wp, np_wp, nActive, ipt
   real(ReKi)                  :: pc(3), corners(3,4)
   real(ReKi)                  :: hy, hz
   real(ReKi),     allocatable :: WPPoints(:,:)
   integer(IntKi), allocatable :: WPLines(:,:)
   type(VTK_Misc)              :: mvtk
   character(1024)             :: WPFileName
   integer(IntKi)              :: ntWidth
   character(16)               :: TurbNum, FmtStrT

   ! Plane half-extents in the local Y and Z (in-plane) directions
   hy = p%y(p%NumRadii-1)
   hz = p%z(p%NumRadii-1)

   ! Zero-padded width sufficient to represent all turbine indices
   ntWidth = max(1, int(floor(log10(real(max(p%NumTurbines, 1), ReKi))) + 1, IntKi))
   write(FmtStrT, '(A,I0,A,I0,A)') '(I', ntWidth, '.', ntWidth, ')'

   do nt_wp = 1, p%NumTurbines
      nActive = NINT(u%NumPlanes(nt_wp))
      if (nActive <= 0) cycle

      allocate(WPPoints(3, 4*nActive))
      allocate(WPLines(2, 4*nActive))

      do np_wp = 0, nActive - 1
         pc = u%p_plane(:, np_wp, nt_wp)
         call PlaneCorners(u%xhat_plane(:, np_wp, nt_wp), pc, hy, hz, corners)

         ipt = 4*np_wp
         WPPoints(:, ipt+1) = corners(:,1)
         WPPoints(:, ipt+2) = corners(:,2)
         WPPoints(:, ipt+3) = corners(:,3)
         WPPoints(:, ipt+4) = corners(:,4)

         ! Four edges of the closed quad outline (0-based point indices for VTK)
         WPLines(:, ipt+1) = (/ ipt,   ipt+1 /)
         WPLines(:, ipt+2) = (/ ipt+1, ipt+2 /)
         WPLines(:, ipt+3) = (/ ipt+2, ipt+3 /)
         WPLines(:, ipt+4) = (/ ipt+3, ipt   /)
      end do

      write(TurbNum, FmtStrT) nt_wp
      WPFileName = trim(p%OutFileFFvtkWakeRoot)//".T"//trim(TurbNum)// &
                   ".WakePlanesWireFrame."//trim(Tstr)//".vtk"

      call vtk_misc_init(mvtk)
      if (vtk_new_ascii_file(WPFileName, &
          "Wake plane wireframes for turbine "//trim(TurbNum)// &
          " at time = "//trim(num2lstr(t))//" seconds.", mvtk)) then
         call vtk_dataset_polydata(WPPoints, mvtk, .false.)
         call vtk_lines(WPLines, mvtk)
         call vtk_close_file(mvtk)
      end if

      deallocate(WPPoints, WPLines)

   end do
end subroutine Write_Planes_WireFrame


!> Write one VTK STRUCTURED_GRID file per active wake plane containing the
!! wake velocity sampled on the plane's structured Y-Z grid. Point
!! coordinates and velocity vectors are written in the global inertial frame.
subroutine Write_Planes_Data(p, u, m, n, t, Tstr)
   type(AWAE_ParameterType), intent(in)    :: p      !< AWAE parameters
   type(AWAE_InputType),     intent(in)    :: u      !< AWAE inputs
   type(AWAE_MiscVarType),   intent(inout) :: m      !< AWAE misc variables
   integer(IntKi),           intent(in)    :: n      !< Current low-resolution time step index
   real(DbKi),               intent(in)    :: t      !< Current simulation time in seconds
   character(*),             intent(in)    :: Tstr   !< Zero-padded time-step string for filenames

   integer(IntKi)              :: nt_wp, np_wp, nActive, ntWidth
   integer(IntKi)              :: jy, kz, idx, nY, nZ
   real(ReKi)                  :: pc(3), xhat(3), yhat(3), zhat(3)
   real(ReKi),     allocatable :: Pts(:,:), Vel(:,:)
   character(1024)             :: WPFileName
   character(16)               :: FmtStrWk, FmtStrT
   character(p%VTK_tWidthPlanes) :: PlaneNum
   character(6)                :: TurbNumStr

   ! Plane grid dimensions (p%y and p%z run from -NumRadii+1 to NumRadii-1)
   nY = 2*p%NumRadii - 1
   nZ = 2*p%NumRadii - 1

   ! Field width for plane index, based on MaxPlanes (1-based count)
   write(FmtStrWk, '(A,I0,A,I0,A)') '(I', p%VTK_tWidthPlanes, '.', p%VTK_tWidthPlanes, ')'
   ! Zero-padded width sufficient to represent all turbine indices
   ntWidth = max(1, int(floor(log10(real(max(p%NumTurbines, 1), ReKi))) + 1, IntKi))
   write(FmtStrT, '(A,I0,A,I0,A)') '(A1,I', ntWidth, '.', ntWidth, ')'

   allocate(Pts(3, nY*nZ))
   allocate(Vel(3, nY*nZ))

   do nt_wp = 1, p%NumTurbines
      ! Turbine number
      write(TurbNumStr, FmtStrT) "T", nt_wp

      ! Number of planes active
      nActive = NINT(u%NumPlanes(nt_wp))

      do np_wp = 0, nActive - 1
         pc   = u%p_plane(:,    np_wp, nt_wp)
         xhat = u%xhat_plane(:, np_wp, nt_wp)
         call PlaneAxes(xhat, yhat, zhat)

         ! Fill points and velocity in VTK natural order (jy fastest, then kz)
         do kz = 1, nZ
            do jy = 1, nY
               idx = jy + (kz-1)*nY
               Pts(:, idx) = pc + p%y(jy-p%NumRadii) * yhat &
                                + p%z(kz-p%NumRadii) * zhat
               Vel(:, idx) = u%Vx_wake(jy-p%NumRadii, kz-p%NumRadii, np_wp, nt_wp) * xhat &
                           + u%Vy_wake(jy-p%NumRadii, kz-p%NumRadii, np_wp, nt_wp) * yhat &
                           + u%Vz_wake(jy-p%NumRadii, kz-p%NumRadii, np_wp, nt_wp) * zhat
            end do
         end do

         ! Per-plane index string with consistent zero-padded width
         write(PlaneNum, FmtStrWk) np_wp

         WPFileName = trim(p%OutFileFFvtkWakeRoot)//"."//trim(TurbNumStr)//".WakePlane_"//trim(PlaneNum)// &
                      "."//trim(Tstr)//".vtk"

         call Write_WakePlane_Data_File(WPFileName, &
              "Wake plane "//trim(PlaneNum)//" at time = "// &
              trim(num2lstr(t))//" seconds.", nY, nZ, Pts, Vel)

      end do

      ! Record how many plane slots (0 .. nActive-1) were written at this VTK output step, for Write_WakePlane_Series.
      ! Indexed by the output index (n/WrDisSkp1), matching Tstr and the series-file loop.
      if (n/p%WrDisSkp1 <= ubound(m%WakeVTK_NumPlanes,1)) m%WakeVTK_NumPlanes(n/p%WrDisSkp1, nt_wp) = nActive
   end do

   deallocate(Pts, Vel)
end subroutine Write_Planes_Data


!> Helper: write a single 2D VTK STRUCTURED_GRID file for one wake plane
!! containing point coordinates and a "WakeVelocity" point-data vector.
subroutine Write_WakePlane_Data_File(WPFileName, label, n1, n2, Pts, Vel)
   character(*),   intent(in) :: WPFileName
   character(*),   intent(in) :: label
   integer(IntKi), intent(in) :: n1, n2
   real(ReKi),     intent(in) :: Pts(:,:)    !< 3 x (n1*n2)
   real(ReKi),     intent(in) :: Vel(:,:)    !< 3 x (n1*n2)
   type(VTK_Misc)             :: mvtk

   call vtk_misc_init(mvtk)
   if (vtk_new_ascii_file(WPFileName, label, mvtk)) then
      call vtk_dataset_structured_grid(Pts, n1, n2, 1, mvtk)
      call vtk_point_data_init(mvtk)
      call vtk_point_data_vector(Vel, "WakeVelocityDeficit", mvtk)
      call vtk_close_file(mvtk)
   end if
end subroutine Write_WakePlane_Data_File


!> Write the final ParaView .vtk.series index files for all wake planes
!! that were output during the simulation.  Called once from AWAE_End.
!! Each series file lists every VTK output step, referencing either the
!! actual per-plane VTK file or a null-data placeholder for steps before
!! the plane first appeared.
subroutine Write_WakePlane_Series(p, m)
   type(AWAE_ParameterType), intent(in) :: p   !< AWAE parameters
   type(AWAE_MiscVarType),   intent(in) :: m   !< AWAE misc variables

   integer(IntKi)              :: nt_wp, np_wp, ntWidth, n_final, n_out
   integer(IntKi)              :: UnSer, out_idx, SerErrStat
   character(ErrMsgLen)        :: SerErrMsg
   character(16)               :: FmtStrWk, FmtStrT
   character(p%VTK_tWidthPlanes) :: PlaneNum
   character(6)                :: TurbNumStr
   character(1024)             :: SeriesFile, baseName, EntryName, VTKprefix
   character(p%VTK_tWidth)     :: TstrOut
   character(32)               :: TimeStr
   real(DbKi)                  :: t_out
   logical                     :: firstEntry

   if (.not. p%WrPlanes) return

   ! Final low-res time step and total number of VTK output steps
   n_final = p%NumDT - 1
   n_out   = n_final / p%WrDisSkp1

   ! Compute basename once (shared across all series files)
   call GetPath(p%OutFileFFvtkWakeRoot, EntryName, baseName)

   ! Format strings for zero-padded plane and turbine numbers
   write(FmtStrWk, '(A,I0,A,I0,A)') '(I', p%VTK_tWidthPlanes, '.', p%VTK_tWidthPlanes, ')'
   ntWidth = max(1, int(floor(log10(real(max(p%NumTurbines, 1), ReKi))) + 1, IntKi))
   write(FmtStrT, '(A,I0,A,I0,A)') '(A1,I', ntWidth, '.', ntWidth, ')'

   do nt_wp = 1, p%NumTurbines
      write(TurbNumStr, FmtStrT) "T", nt_wp
      do np_wp = 0, p%MaxPlanes - 1
         ! Skip plane slots that were never written during the simulation
         if (.not. any(WakePlaneWritten(m%WakeVTK_NumPlanes(:, nt_wp), np_wp))) cycle

         write(PlaneNum, FmtStrWk) np_wp
         VTKprefix  = trim(TurbNumStr)//".WakePlane_"//trim(PlaneNum)
         SeriesFile = trim(p%OutFileFFvtkWakeRoot)//"."//trim(VTKprefix)//".vtk.series"

         !$OMP critical(fileopen_critical)
         call GetNewUnit(UnSer, SerErrStat, SerErrMsg)
         call OpenFOutFile(UnSer, SeriesFile, SerErrStat, SerErrMsg)
         !$OMP end critical(fileopen_critical)
         if (SerErrStat >= AbortErrLev) cycle

         write(UnSer, '(A)') '{'
         write(UnSer, '(A)') '  "file-series-version" : "1.0",'
         write(UnSer, '(A)') '  "files" : ['

         firstEntry = .true.
         do out_idx = 0, n_out
            t_out = real(out_idx, DbKi) * real(p%WrDisSkp1, DbKi) * p%dt_low
            write(TstrOut, '(i'//trim(Num2LStr(p%VTK_tWidth))//'.'// &
                  trim(Num2LStr(p%VTK_tWidth))//')') out_idx

            ! Steps at which this slot was not written (before the plane first appeared, or while the turbine had
            ! fewer planes) point to the null plane, so the series never names a file that does not exist
            if (WakePlaneWritten(m%WakeVTK_NumPlanes(out_idx, nt_wp), np_wp)) then
               EntryName = trim(baseName)//"."//trim(VTKprefix)//"."//trim(TstrOut)//".vtk"
            else
               EntryName = trim(p%OutFileFFvtkWakeNullData)
            endif

            write(TimeStr, '(F14.5)') t_out
            if (firstEntry) then
               write(UnSer, '(A,A,A,A,A)') '    { "name" : "', trim(EntryName), &
                                           '", "time" : ', trim(TimeStr), ' }'
               firstEntry = .false.
            else
               write(UnSer, '(A,A,A,A,A)') '   ,{ "name" : "', trim(EntryName), &
                                           '", "time" : ', trim(TimeStr), ' }'
            end if
         end do

         write(UnSer, '(A)') '  ]'
         write(UnSer, '(A)') '}'

         !$OMP critical(fileopen_critical)
         close(UnSer)
         !$OMP end critical(fileopen_critical)
      end do
   end do
end subroutine Write_WakePlane_Series

!> Was the data file of wake-plane slot np written at a VTK output step where NumPlanesWritten slots were written?
!! Slots are written contiguously from 0, so slot np exists at that step only if np < NumPlanesWritten.
elemental logical function WakePlaneWritten(NumPlanesWritten, np)
   integer(IntKi), intent(in) :: NumPlanesWritten  !< Number of plane slots written at the output step (0 = none)
   integer(IntKi), intent(in) :: np                !< Plane slot (0-based)
   WakePlaneWritten = np < NumPlanesWritten
end function WakePlaneWritten


!> Write a zeroed-out "null" wake-plane VTK file used as a placeholder
!! in the ParaView series for time steps before a plane first appears.
subroutine Write_NullPlane(OutFileVTKwakeDir, p)
   character(*),             intent(in) :: OutFileVTKwakeDir  !< Directory for VTK wake output files
   type(AWAE_ParameterType), intent(in) :: p                  !< AWAE parameters

   real(ReKi), allocatable :: PtsVel(:,:)
   integer(IntKi)          :: nY, nZ

   nY = 2*p%NumRadii - 1
   nZ = 2*p%NumRadii - 1
   allocate(PtsVel(3, nY*nZ))
   PtsVel = 0.0_ReKi
   call Write_WakePlane_Data_File(trim(OutFileVTKwakeDir)//PathSep//p%OutFileFFvtkWakeNullData, &
        "Wake plane NULL at time = NULL seconds.", nY, nZ, PtsVel, PtsVel)
   deallocate(PtsVel)
end subroutine Write_NullPlane


!> Write one ParaView .vtk.series index file per turbine for the wireframe
!! VTK files produced by Write_Planes_WireFrame.  Called once from AWAE_End.
subroutine Write_WireFrame_Series(p)
   type(AWAE_ParameterType), intent(in) :: p   !< AWAE parameters

   integer(IntKi)              :: nt_wp, ntWidth, n_out
   integer(IntKi)              :: UnSer, out_idx, SerErrStat
   character(ErrMsgLen)        :: SerErrMsg
   character(16)               :: FmtStrT, TurbNum
   character(1024)             :: SeriesFile, baseName, EntryName
   character(p%VTK_tWidth)     :: TstrOut
   character(32)               :: TimeStr
   real(DbKi)                  :: t_out
   logical                     :: firstEntry

   if (.not. p%WrPlanes) return

   ! Total number of VTK output steps
   n_out = (p%NumDT - 1) / p%WrDisSkp1

   ! Compute basename once (filename portion of OutFileFFvtkWakeRoot)
   call GetPath(p%OutFileFFvtkWakeRoot, EntryName, baseName)

   ! Format string for zero-padded turbine number
   ntWidth = max(1, int(floor(log10(real(max(p%NumTurbines, 1), ReKi))) + 1, IntKi))
   write(FmtStrT, '(A,I0,A,I0,A)') '(I', ntWidth, '.', ntWidth, ')'

   do nt_wp = 1, p%NumTurbines
      write(TurbNum, FmtStrT) nt_wp

      SeriesFile = trim(p%OutFileFFvtkWakeRoot)//".T"//trim(TurbNum)// &
                   ".WakePlanesWireFrame.vtk.series"

      !$OMP critical(fileopen_critical)
      call GetNewUnit(UnSer, SerErrStat, SerErrMsg)
      call OpenFOutFile(UnSer, SeriesFile, SerErrStat, SerErrMsg)
      !$OMP end critical(fileopen_critical)
      if (SerErrStat >= AbortErrLev) cycle

      write(UnSer, '(A)') '{'
      write(UnSer, '(A)') '  "file-series-version" : "1.0",'
      write(UnSer, '(A)') '  "files" : ['

      firstEntry = .true.
      do out_idx = 0, n_out
         t_out = real(out_idx, DbKi) * real(p%WrDisSkp1, DbKi) * p%dt_low
         write(TstrOut, '(i'//trim(Num2LStr(p%VTK_tWidth))//'.'// &
               trim(Num2LStr(p%VTK_tWidth))//')') out_idx

         EntryName = trim(baseName)//".T"//trim(TurbNum)// &
                     ".WakePlanesWireFrame."//trim(TstrOut)//".vtk"

         write(TimeStr, '(F14.5)') t_out
         if (firstEntry) then
            write(UnSer, '(A,A,A,A,A)') '    { "name" : "', trim(EntryName), &
                                        '", "time" : ', trim(TimeStr), ' }'
            firstEntry = .false.
         else
            write(UnSer, '(A,A,A,A,A)') '   ,{ "name" : "', trim(EntryName), &
                                        '", "time" : ', trim(TimeStr), ' }'
         end if
      end do

      write(UnSer, '(A)') '  ]'
      write(UnSer, '(A)') '}'

      !$OMP critical(fileopen_critical)
      close(UnSer)
      !$OMP end critical(fileopen_critical)
   end do
end subroutine Write_WireFrame_Series


!> Write a ParaView .vtk.series index file for one disturbed-wind output
!! slice (XY, YZ, or XZ).  The slice label and 1-based index select which
!! series of per-timestep VTK files to reference.
subroutine Write_DisWind_Series(p, sliceLabel, iSlice)
   type(AWAE_ParameterType), intent(in) :: p          !< AWAE parameters
   character(*),             intent(in) :: sliceLabel  !< "DisXY", "DisYZ", or "DisXZ"
   integer(IntKi),           intent(in) :: iSlice      !< 1-based slice index

   integer(IntKi)              :: n_out
   integer(IntKi)              :: UnSer, out_idx, SerErrStat
   character(ErrMsgLen)        :: SerErrMsg
   character(1024)             :: SeriesFile, baseName, EntryName
   character(p%VTK_tWidth)     :: TstrOut
   character(32)               :: TimeStr
   character(3)                :: PlaneNumStr
   real(DbKi)                  :: t_out
   logical                     :: firstEntry

   ! Total number of VTK output steps
   n_out = (p%NumDT - 1) / p%WrDisSkp1

   ! 3-digit zero-padded slice index (matches CalcOutput naming)
   write(PlaneNumStr, '(i3.3)') iSlice

   ! Compute basename (filename portion of OutFileFFvtkRoot)
   call GetPath(p%OutFileFFvtkRoot, EntryName, baseName)

   ! Series filename
   SeriesFile = trim(p%OutFileFFvtkRoot)//".Low."//trim(sliceLabel)//PlaneNumStr//".vtk.series"

   !$OMP critical(fileopen_critical)
   call GetNewUnit(UnSer, SerErrStat, SerErrMsg)
   call OpenFOutFile(UnSer, SeriesFile, SerErrStat, SerErrMsg)
   !$OMP end critical(fileopen_critical)
   if (SerErrStat >= AbortErrLev) return

   write(UnSer, '(A)') '{'
   write(UnSer, '(A)') '  "file-series-version" : "1.0",'
   write(UnSer, '(A)') '  "files" : ['

   firstEntry = .true.
   do out_idx = 0, n_out
      t_out = real(out_idx, DbKi) * real(p%WrDisSkp1, DbKi) * p%dt_low
      write(TstrOut, '(i'//trim(Num2LStr(p%VTK_tWidth))//'.'// &
            trim(Num2LStr(p%VTK_tWidth))//')') out_idx

      EntryName = trim(baseName)//".Low."//trim(sliceLabel)//PlaneNumStr//"."//trim(TstrOut)//DisWindVTKExt(p)

      write(TimeStr, '(F14.5)') t_out
      if (firstEntry) then
         write(UnSer, '(A,A,A,A,A)') '    { "name" : "', trim(EntryName), &
                                     '", "time" : ', trim(TimeStr), ' }'
         firstEntry = .false.
      else
         write(UnSer, '(A,A,A,A,A)') '   ,{ "name" : "', trim(EntryName), &
                                     '", "time" : ', trim(TimeStr), ' }'
      end if
   end do

   write(UnSer, '(A)') '  ]'
   write(UnSer, '(A)') '}'

   !$OMP critical(fileopen_critical)
   close(UnSer)
   !$OMP end critical(fileopen_critical)
end subroutine Write_DisWind_Series

!> Flag the AMReX boxes that the masked reader reads: a box is read when any
!! cell of ReadMask in its X-Y footprint is nonzero (all heights).
pure function AMReXBoxReadFlags(BoxLo, BoxHi, ReadMask) result(BoxRead)
   integer(IntKi), intent(in) :: BoxLo(:,:)          !< Lower corner of each box (0-based grid index), (3, nBoxes)
   integer(IntKi), intent(in) :: BoxHi(:,:)          !< Upper corner of each box (0-based grid index), (3, nBoxes)
   integer(IntKi), intent(in) :: ReadMask(0:,0:)     !< X-Y cells needed (nonzero)
   logical                    :: BoxRead(size(BoxLo, 2))

   integer(IntKi) :: ib

   do ib = 1, size(BoxLo, 2)
      BoxRead(ib) = any(ReadMask(BoxLo(1,ib):BoxHi(1,ib), BoxLo(2,ib):BoxHi(2,ib)) /= 0)
   end do
end function AMReXBoxReadFlags


!> Corners and edges of one AMReX box drawn at its cell faces. Cell index i
!! spans oXYZ + (i - 0.5)*dXYZ to oXYZ + (i + 0.5)*dXYZ. Lines hold 0-based
!! point indices for VTK.
pure subroutine BoxWireframe(lo, hi, oXYZ, dXYZ, Points, Lines)
   integer(IntKi), intent(in   ) :: lo(3)          !< Lower corner cell (0-based grid index)
   integer(IntKi), intent(in   ) :: hi(3)          !< Upper corner cell (0-based grid index)
   real(ReKi),     intent(in   ) :: oXYZ(3)        !< Origin of the grid
   real(ReKi),     intent(in   ) :: dXYZ(3)        !< Grid spacing
   real(ReKi),     intent(  out) :: Points(3,8)    !< Box corners
   integer(IntKi), intent(  out) :: Lines(2,12)    !< Box edges

   real(ReKi)     :: xyz0(3), xyz1(3)
   integer(IntKi) :: ic, d, ie

   xyz0 = oXYZ + (real(lo, ReKi) - 0.5_ReKi)*dXYZ
   xyz1 = oXYZ + (real(hi, ReKi) + 0.5_ReKi)*dXYZ

   ! Point ic-1 has bit d-1 of (ic-1) set when its coordinate d is the upper face
   do ic = 0, 7
      do d = 1, 3
         if (btest(ic, d-1)) then
            Points(d, ic+1) = xyz1(d)
         else
            Points(d, ic+1) = xyz0(d)
         end if
      end do
   end do

   ! Each edge joins two points that differ in one bit
   ie = 0
   do d = 1, 3
      do ic = 0, 7
         if (.not. btest(ic, d-1)) then
            ie = ie + 1
            Lines(:, ie) = (/ ic, ic + 2**(d-1) /)
         end if
      end do
   end do
end subroutine BoxWireframe


!> Write the low-resolution AMReX boxes read for step n as a wireframe to a
!! VTK polydata file named .Low.AMReXBoxes.<Tstr>.vtk. Each edge carries the
!! 0-based box index in Level_0/Cell_H as cell data (BoxIndex).
subroutine Write_AMReX_Boxes(p, m, n, t, Tstr, ErrStat, ErrMsg)
   type(AWAE_ParameterType), intent(in   ) :: p        !< AWAE parameters
   type(AWAE_MiscVarType),   intent(in   ) :: m        !< AWAE misc variables
   integer(IntKi),           intent(in   ) :: n        !< Current low-resolution time step index
   real(DbKi),               intent(in   ) :: t        !< Current simulation time in seconds
   character(*),             intent(in   ) :: Tstr     !< Zero-padded time-step string for filenames
   integer(IntKi),           intent(  out) :: ErrStat  !< Error status
   character(*),             intent(  out) :: ErrMsg   !< Error message

   character(*), parameter     :: RoutineName = 'Write_AMReX_Boxes'
   integer(IntKi)              :: ErrStat2
   character(ErrMsgLen)        :: ErrMsg2
   integer(IntKi), allocatable :: BoxLo(:,:), BoxHi(:,:)
   logical,        allocatable :: BoxRead(:)
   real(ReKi),     allocatable :: Points(:,:)
   integer(IntKi), allocatable :: Lines(:,:), BoxIndex(:)
   integer(IntKi)              :: nBoxes, nRead, ib, k
   type(VTK_Misc)              :: mvtk
   character(1024)             :: FileName

   ErrStat = ErrID_None
   ErrMsg  = ""

   call AMReXBoxLayout(0, n, p, p%LowRes%nXYZ, BoxLo, BoxHi, ErrStat2, ErrMsg2)
   call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   if (ErrStat >= AbortErrLev) return
   nBoxes = size(BoxLo, 2)

   allocate(BoxRead(nBoxes))
   if (m%ReadFullDomain) then
      BoxRead = .true.
   else
      BoxRead = AMReXBoxReadFlags(BoxLo, BoxHi, m%ReadMask)
   end if
   nRead = count(BoxRead)

   if (.not. m%ReadFullDomain .and. m%LowBoxesReadStep >= 0 .and. nRead /= m%LowBoxesReadStep) then
      call SetErrStat(ErrID_Warn, 'AMReX box wireframe has '//trim(Num2LStr(nRead))//' boxes read at step '// &
                      trim(Num2LStr(n))//', but the reader read '//trim(Num2LStr(m%LowBoxesReadStep))//'.', &
                      ErrStat, ErrMsg, RoutineName)
   end if

   allocate(Points(3, 8*nRead), Lines(2, 12*nRead), BoxIndex(12*nRead))
   k = 0
   do ib = 1, nBoxes
      if (.not. BoxRead(ib)) cycle
      call BoxWireframe(BoxLo(:,ib), BoxHi(:,ib), p%LowRes%oXYZ, p%LowRes%dXYZ, &
                        Points(:, 8*k+1:8*k+8), Lines(:, 12*k+1:12*k+12))
      Lines(:, 12*k+1:12*k+12) = Lines(:, 12*k+1:12*k+12) + 8*k
      BoxIndex(12*k+1:12*k+12) = ib - 1
      k = k + 1
   end do

   FileName = trim(p%OutFileFFvtkRoot)//".Low.AMReXBoxes."//trim(Tstr)//".vtk"
   call vtk_misc_init(mvtk)
   if (vtk_new_ascii_file(FileName, "AMReX low-resolution boxes read ("//trim(Num2LStr(nRead))//" of "// &
                          trim(Num2LStr(nBoxes))//") at time = "//trim(num2lstr(t))//" seconds.", mvtk)) then
      call vtk_dataset_polydata(Points, mvtk, .false.)
      call vtk_lines(Lines, mvtk)
      call vtk_cell_data_init(mvtk)
      call vtk_cell_data_scalar(BoxIndex, "BoxIndex", mvtk)
      call vtk_close_file(mvtk)
   end if
end subroutine Write_AMReX_Boxes


!> Wireframes of the low-res grid chunks flagged in HasWake: one 12-edge box per
!! chunk, over the full height, drawn at the cell faces with BoxWireframe. Chunk grid
!! indices (iSubGridX/Y, 1-based) become 0-based box corners. Cell data per edge:
!! ChunkIndex (1-based index into Chunks) and ChunkIX/ChunkIY (chunk%iChunk(1:2)).
!! With no chunk flagged the outputs have zero size.
pure subroutine ChunkWireframes(Chunks, HasWake, nZ, oXYZ, dXYZ, Points, Lines, ChunkIndex, ChunkIX, ChunkIY)
   type(LRGChunkType),          intent(in   ) :: Chunks(:)        !< Low-res grid chunks
   logical,                     intent(in   ) :: HasWake(:)       !< Flag per chunk: chunk in use
   integer(IntKi),              intent(in   ) :: nZ               !< Number of low-res grid points in Z
   real(ReKi),                  intent(in   ) :: oXYZ(3)          !< Origin of the low-res grid
   real(ReKi),                  intent(in   ) :: dXYZ(3)          !< Low-res grid spacing
   real(ReKi),     allocatable, intent(  out) :: Points(:,:)      !< (3, 8*nUsed) box corners
   integer(IntKi), allocatable, intent(  out) :: Lines(:,:)       !< (2, 12*nUsed) edges, 0-based point indices
   integer(IntKi), allocatable, intent(  out) :: ChunkIndex(:)    !< (12*nUsed) chunk index per edge
   integer(IntKi), allocatable, intent(  out) :: ChunkIX(:)       !< (12*nUsed) chunk X index per edge
   integer(IntKi), allocatable, intent(  out) :: ChunkIY(:)       !< (12*nUsed) chunk Y index per edge

   integer(IntKi) :: nUsed, c, k, lo(3), hi(3)

   nUsed = count(HasWake)
   allocate(Points(3, 8*nUsed), Lines(2, 12*nUsed), ChunkIndex(12*nUsed), ChunkIX(12*nUsed), ChunkIY(12*nUsed))

   k = 0
   do c = 1, size(Chunks)
      if (.not. HasWake(c)) cycle
      lo = [Chunks(c)%iSubGridX(1), Chunks(c)%iSubGridY(1), 1_IntKi] - 1
      hi = [Chunks(c)%iSubGridX(2), Chunks(c)%iSubGridY(2), nZ     ] - 1
      call BoxWireframe(lo, hi, oXYZ, dXYZ, Points(:, 8*k+1:8*k+8), Lines(:, 12*k+1:12*k+12))
      Lines(:, 12*k+1:12*k+12) = Lines(:, 12*k+1:12*k+12) + 8*k
      ChunkIndex(12*k+1:12*k+12) = c
      ChunkIX(12*k+1:12*k+12)    = Chunks(c)%iChunk(1)
      ChunkIY(12*k+1:12*k+12)    = Chunks(c)%iChunk(2)
      k = k + 1
   end do
end subroutine ChunkWireframes


!> Write the low-res grid chunks in use at this step (m%LowResChunkHasWake, from the
!! kd-tree search in AWAE_CalcOutput) as a wireframe to a VTK polydata file named
!! .Low.kdtreeChunks.<Tstr>.vtk. A step with no chunk in use gives a file with no points.
subroutine Write_WakeChunks(p, m, t, Tstr, ErrStat, ErrMsg)
   type(AWAE_ParameterType), intent(in   ) :: p        !< AWAE parameters
   type(AWAE_MiscVarType),   intent(in   ) :: m        !< AWAE misc variables
   real(DbKi),               intent(in   ) :: t        !< Current simulation time in seconds
   character(*),             intent(in   ) :: Tstr     !< Zero-padded time-step string for filenames
   integer(IntKi),           intent(  out) :: ErrStat  !< Error status
   character(*),             intent(  out) :: ErrMsg   !< Error message

   real(ReKi),     allocatable :: Points(:,:)
   integer(IntKi), allocatable :: Lines(:,:), ChunkIndex(:), ChunkIX(:), ChunkIY(:)
   type(VTK_Misc)              :: mvtk
   character(1024)             :: FileName

   ErrStat = ErrID_None
   ErrMsg  = ""

   call ChunkWireframes(p%LowRes%WakeChunks, m%LowResChunkHasWake, p%LowRes%nXYZ(3), p%LowRes%oXYZ, p%LowRes%dXYZ, &
                        Points, Lines, ChunkIndex, ChunkIX, ChunkIY)

   FileName = trim(p%OutFileFFvtkRoot)//".Low.kdtreeChunks."//trim(Tstr)//".vtk"
   call vtk_misc_init(mvtk)
   if (vtk_new_ascii_file(FileName, "Low-resolution wake chunks in use ("//trim(Num2LStr(count(m%LowResChunkHasWake)))// &
                          " of "//trim(Num2LStr(size(p%LowRes%WakeChunks)))//") at time = "//trim(num2lstr(t))// &
                          " seconds.", mvtk)) then
      call vtk_dataset_polydata(Points, mvtk, .false.)
      call vtk_lines(Lines, mvtk)
      call vtk_cell_data_init(mvtk)
      call vtk_cell_data_scalar(ChunkIndex, "ChunkIndex", mvtk)
      call vtk_cell_data_scalar(ChunkIX, "ChunkIX", mvtk)
      call vtk_cell_data_scalar(ChunkIY, "ChunkIY", mvtk)
      call vtk_close_file(mvtk)
   end if
end subroutine Write_WakeChunks


!> Write a ParaView .vtk.series index file for files written at every VTK
!! output step and named <OutFileFFvtkRoot>.<label>.<Tstr><ext>
!! (label = Low.AMReXBoxes, Low.kdtreeChunks, Low.Dis or HighT<n>.Dis).
!! The series file is <OutFileFFvtkRoot>.<label>.vtk.series.
subroutine Write_Step_Series(p, label, ext)
   type(AWAE_ParameterType), intent(in) :: p          !< AWAE parameters
   character(*),             intent(in) :: label      !< File label, e.g. Low.AMReXBoxes
   character(*),             intent(in) :: ext        !< Extension of the listed files: ".vtk" or ".bin.vtk"

   integer(IntKi)              :: n_out
   integer(IntKi)              :: UnSer, out_idx, SerErrStat
   character(ErrMsgLen)        :: SerErrMsg
   character(1024)             :: SeriesFile, baseName, EntryName
   character(p%VTK_tWidth)     :: TstrOut
   character(32)               :: TimeStr
   real(DbKi)                  :: t_out
   logical                     :: firstEntry

   ! Total number of VTK output steps
   n_out = (p%NumDT - 1) / p%WrDisSkp1

   call GetPath(p%OutFileFFvtkRoot, EntryName, baseName)
   SeriesFile = trim(p%OutFileFFvtkRoot)//"."//trim(label)//".vtk.series"

   !$OMP critical(fileopen_critical)
   call GetNewUnit(UnSer, SerErrStat, SerErrMsg)
   call OpenFOutFile(UnSer, SeriesFile, SerErrStat, SerErrMsg)
   !$OMP end critical(fileopen_critical)
   if (SerErrStat >= AbortErrLev) return

   write(UnSer, '(A)') '{'
   write(UnSer, '(A)') '  "file-series-version" : "1.0",'
   write(UnSer, '(A)') '  "files" : ['

   firstEntry = .true.
   do out_idx = 0, n_out
      t_out = real(out_idx, DbKi) * real(p%WrDisSkp1, DbKi) * p%dt_low
      write(TstrOut, '(i'//trim(Num2LStr(p%VTK_tWidth))//'.'// &
            trim(Num2LStr(p%VTK_tWidth))//')') out_idx

      EntryName = trim(baseName)//"."//trim(label)//"."//trim(TstrOut)//ext

      write(TimeStr, '(F14.5)') t_out
      if (firstEntry) then
         write(UnSer, '(A,A,A,A,A)') '    { "name" : "', trim(EntryName), &
                                     '", "time" : ', trim(TimeStr), ' }'
         firstEntry = .false.
      else
         write(UnSer, '(A,A,A,A,A)') '   ,{ "name" : "', trim(EntryName), &
                                     '", "time" : ', trim(TimeStr), ' }'
      end if
   end do

   write(UnSer, '(A)') '  ]'
   write(UnSer, '(A)') '}'

   !$OMP critical(fileopen_critical)
   close(UnSer)
   !$OMP end critical(fileopen_critical)
end subroutine Write_Step_Series

end module AWAE_vtk
