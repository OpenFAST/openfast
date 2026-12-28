!**********************************************************************************************************************************
! LICENSING
! Copyright (C) 2024-2025  National Renewable Energy Laboratory
! Copyright (C) 2025-2026  National Laboratory of the Rockies
!
!    This file is part of FAST.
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
!**********************************************************************************************************************************
!> This module contains routines used by FAST to map meshes and values between modules for transfering data and doing linearization.

module FAST_Mapping

use FAST_Types
use FAST_ModTypes
use ExtLoads
use ExternalInflow

implicit none

private
public :: FAST_InitMappings
public :: FAST_LinearizeMappings
public :: FAST_ResetRemapFlags
public :: FAST_InputSolve
public :: FAST_ResetMappingReady
public :: FAST_InputFieldName, FAST_OutputFieldName
public :: FlexTopo_ParseSpec

! Free-form primary input file: the module instances and the connections are read from the MODULES and CONNECTIONS tables of
! the primary input file; the module switches (Comp*) are not read. Both tables are kept in the glue-code parameters
! (p_FAST%FlexInst and p_FAST%FlexConn), not in variables of this module, so that they belong to one model and are restored
! by a restart from a checkpoint file. The routines below take the glue-code parameters as their first argument.
integer(IntKi), parameter, public   :: FlexInstMaxOpt = 64     !< Maximum number of option words on a row of the module table (size of FlexInst%Opt)
integer(IntKi), parameter           :: FlexRowLen = 4096       !< Maximum length of a row of the module table or the connection table
integer(IntKi), parameter, public   :: InputFormat_Standard = 1   !< Primary input file with module switches and module input files
integer(IntKi), parameter, public   :: InputFormat_FreeForm = 2   !< Primary input file with a module table and a connection table
public :: FlexTopo_ReadFstTables, FlexTopo_InitOrder, FlexTopo_ConnSrc, FlexTopo_HasConn, FlexTopo_Count
public :: FlexTopo_OptAt, FlexTopo_HasOpt, FlexTopo_ParsePort, FlexTopo_ResolvePort, FlexTopo_MaxPortIdx
public :: FlexTopo_OptRot, FlexTopo_MotionOrder, FlexTopo_CheckPorts, FlexTopo_OptAtNum, FlexTopo_MaxAtNum
public :: FlexTopo_SrvDSubDyn, FlexTopo_SrvDMoorDyn, FlexTopo_ExtPtfmHD

integer(IntKi), parameter  :: Xfr_Invalid = 0, &
                              Xfr_Point_to_Point = 1, &
                              Xfr_Line2_to_Point = 2, &
                              Xfr_Point_to_Line2 = 3, &
                              Xfr_Line2_to_Line2 = 4

character(24), parameter   :: Custom_ED_to_ExtLd = 'ED -> ExtLd', &
                              Custom_SrvD_to_AD = 'SrvD -> AD', &
                              Custom_ED_to_ADsk = 'ED -> ADsk', &
                              Custom_SED_to_ADsk = 'SED -> ADsk', &
                              Custom_SED_to_IfW = 'SED -> IfW', &
                              Custom_ED_to_IfW = 'ED -> IfW', &
                              Custom_SrvD_to_IfW = 'SrvD -> IfW', &
                              Custom_BD_to_SrvD = 'BD -> SrvD', &
                              Custom_ED_to_SrvD = 'ED -> SrvD', &
                              Custom_SED_to_SrvD = 'SED -> SrvD', &
                              Custom_ExtInfw_to_AD = 'ExtInfw -> AD', &
                              Custom_ExtInfw_to_SrvD = 'ExtInfw -> SrvD', &
                              Custom_IfW_to_SrvD = 'IfW -> SrvD', &
                              Custom_SrvD_to_ED = 'SrvD -> ED', &
                              Custom_SrvD_to_SED = 'SrvD -> SED', &
                              Custom_SrvD_to_SD = 'SrvD -> SD', &
                              Custom_SrvD_to_MD = 'SrvD -> MD', &
                              Custom_AD_to_ExtInfw = 'AD -> ExtInfw', &
                              Custom_ED_Tower_Damping = 'ED Tower Damping', &
                              Custom_ED_Blade_Damping = 'ED Blade Damping', &
                              Custom_BD_Blade_Damping = 'BD Blade Damping', &
                              Custom_FF_to_ED = 'FF -> ED', &
                              Custom_FF_to_SD = 'FF -> SD'

contains

subroutine FAST_InputMeshPointer(ModData, Turbine, MeshLoc, Mesh, iInput, ErrStat, ErrMsg)
   type(ModDataType), intent(in)                :: ModData
   type(DatLoc), intent(in)                     :: MeshLoc
   type(FAST_TurbineType), target, intent(in)   :: Turbine
   type(MeshType), pointer, intent(out)         :: Mesh
   integer(IntKi), intent(in)                   :: iInput
   integer(IntKi), intent(out)                  :: ErrStat
   character(*), intent(out)                    :: ErrMsg

   ErrStat = ErrID_None
   ErrMsg = ""

   nullify (Mesh)

   select case (ModData%ID)
   case (Module_AD)
      Mesh => AD_InputMeshPointer(Turbine%AD%Input(iInput)%rotors(ModData%Ins), MeshLoc)
   case (Module_ADsk)
      Mesh => ADsk_InputMeshPointer(Turbine%ADsk%Input(iInput), MeshLoc)
   case (Module_BD)
      Mesh => BD_InputMeshPointer(Turbine%BD%Input(iInput, ModData%Ins), MeshLoc)
   case (Module_ED)
      Mesh => ED_InputMeshPointer(Turbine%ED%Input(iInput, ModData%Ins), MeshLoc)
   case (Module_SED)
      Mesh => SED_InputMeshPointer(Turbine%SED%Input(iInput), MeshLoc)
   case (Module_RD)
      Mesh => RD_InputMeshPointer(Turbine%RD%Input(iInput), MeshLoc)
   case (Module_ExtInfw)
      ! ExtInfw doesn't have the typical input structure, using u
      Mesh => ExtInfw_InputMeshPointer(Turbine%ExtInfw%u, MeshLoc)
   case (Module_ExtLd)
      ! ExtLd doesn't have the typical input structure, using u
      Mesh => ExtLd_InputMeshPointer(Turbine%ExtLd%u, MeshLoc)
   case (Module_ExtPtfm)
      Mesh => ExtPtfm_InputMeshPointer(Turbine%ExtPtfm%Input(iInput, ModData%Ins), MeshLoc)
   case (Module_FEAM)
      Mesh => FEAM_InputMeshPointer(Turbine%FEAM%Input(iInput), MeshLoc)
   case (Module_HD)
      Mesh => HydroDyn_InputMeshPointer(Turbine%HD%Input(iInput, ModData%Ins), MeshLoc)
   case (Module_IceD)
      Mesh => IceD_InputMeshPointer(Turbine%IceD%Input(iInput, ModData%Ins), MeshLoc)
   case (Module_IceF)
      Mesh => IceFloe_InputMeshPointer(Turbine%IceF%Input(iInput), MeshLoc)
   case (Module_IfW)
      Mesh => InflowWind_InputMeshPointer(Turbine%IfW%Input(iInput), MeshLoc)
   case (Module_MAP)
      Mesh => MAP_InputMeshPointer(Turbine%MAP%Input(iInput), MeshLoc)
   case (Module_MD)
      Mesh => MD_InputMeshPointer(Turbine%MD%Input(iInput), MeshLoc)
   case (Module_Orca)
      Mesh => Orca_InputMeshPointer(Turbine%Orca%Input(iInput), MeshLoc)
   case (Module_SD)
      Mesh => SD_InputMeshPointer(Turbine%SD%Input(iInput, ModData%Ins), MeshLoc)
   case (Module_SeaSt)
      Mesh => SeaSt_InputMeshPointer(Turbine%SeaSt%Input(iInput), MeshLoc)
   case (Module_SlD)
      Mesh => SlD_InputMeshPointer(Turbine%SlD%Input(iInput, ModData%Ins), MeshLoc)
   case (Module_SrvD)
      Mesh => SrvD_InputMeshPointer(Turbine%SrvD%Input(iInput, ModData%Ins), MeshLoc)
   case default
      ErrStat = ErrID_Fatal
      ErrMsg = "Unsupported module: "//ModData%Abbr
      return
   end select

   if (.not. associated(Mesh)) then
      ErrStat = ErrID_Fatal
      ErrMsg = "Mesh not found in module "//ModData%Abbr// &
               ", Num="//trim(Num2LStr(MeshLoc%Num))// &
               ", i1="//trim(Num2LStr(MeshLoc%i1))// &
               ", i2="//trim(Num2LStr(MeshLoc%i2))// &
               ", i3="//trim(Num2LStr(MeshLoc%i3))
      return
   end if
end subroutine


subroutine FAST_OutputMeshPointer(ModData, Turbine, MeshLoc, Mesh, ErrStat, ErrMsg)
   type(ModDataType), intent(in)                   :: ModData
   type(DatLoc), intent(in)                        :: MeshLoc
   type(FAST_TurbineType), target, intent(inout)   :: Turbine
   type(MeshType), pointer, intent(out)            :: Mesh
   integer(IntKi), intent(out)                     :: ErrStat
   character(*), intent(out)                       :: ErrMsg

   ErrStat = ErrID_None
   ErrMsg = ""

   nullify (Mesh)

   select case (ModData%ID)
   case (Module_AD)
      Mesh => AD_OutputMeshPointer(Turbine%AD%y%rotors(ModData%Ins), MeshLoc)
   case (Module_ADsk)
      Mesh => ADsk_OutputMeshPointer(Turbine%ADsk%y, MeshLoc)
   case (Module_BD)
      Mesh => BD_OutputMeshPointer(Turbine%BD%y(ModData%Ins), MeshLoc)
   case (Module_ED)
      Mesh => ED_OutputMeshPointer(Turbine%ED%y(ModData%Ins), MeshLoc)
   case (Module_SED)
      Mesh => SED_OutputMeshPointer(Turbine%SED%y, MeshLoc)
   case (Module_RD)
      Mesh => RD_OutputMeshPointer(Turbine%RD%y, MeshLoc)
   case (Module_ExtInfw)
      Mesh => ExtInfw_OutputMeshPointer(Turbine%ExtInfw%y, MeshLoc)
   case (Module_ExtLd)
      Mesh => ExtLd_OutputMeshPointer(Turbine%ExtLd%y, MeshLoc)
   case (Module_ExtPtfm)
      Mesh => ExtPtfm_OutputMeshPointer(Turbine%ExtPtfm%y(ModData%Ins), MeshLoc)
   case (Module_FEAM)
      Mesh => FEAM_OutputMeshPointer(Turbine%FEAM%y, MeshLoc)
   case (Module_HD)
      Mesh => HydroDyn_OutputMeshPointer(Turbine%HD%y(ModData%Ins), MeshLoc)
   case (Module_IceD)
      Mesh => IceD_OutputMeshPointer(Turbine%IceD%y(ModData%Ins), MeshLoc)
   case (Module_IceF)
      Mesh => IceFloe_OutputMeshPointer(Turbine%IceF%y, MeshLoc)
   case (Module_IfW)
      Mesh => InflowWind_OutputMeshPointer(Turbine%IfW%y, MeshLoc)
   case (Module_MAP)
      Mesh => MAP_OutputMeshPointer(Turbine%MAP%y, MeshLoc)
   case (Module_MD)
      Mesh => MD_OutputMeshPointer(Turbine%MD%y, MeshLoc)
   case (Module_Orca)
      Mesh => Orca_OutputMeshPointer(Turbine%Orca%y, MeshLoc)
   case (Module_SD)
      Mesh => SD_OutputMeshPointer(Turbine%SD%y(ModData%Ins), MeshLoc)
   case (Module_SeaSt)
      Mesh => SeaSt_OutputMeshPointer(Turbine%SeaSt%y, MeshLoc)
   case (Module_SlD)
      Mesh => SlD_OutputMeshPointer(Turbine%SlD%y(ModData%Ins), MeshLoc)
   case (Module_SrvD)
      Mesh => SrvD_OutputMeshPointer(Turbine%SrvD%y(ModData%Ins), MeshLoc)
   case default
      ErrStat = ErrID_Fatal
      ErrMsg = "Unsupported module: "//ModData%Abbr
      return
   end select

   if (.not. associated(Mesh)) then
      ErrStat = ErrID_Fatal
      ErrMsg = "Mesh not found in module "//ModData%Abbr// &
               ", Num="//trim(Num2LStr(MeshLoc%Num))// &
               ", i1="//trim(Num2LStr(MeshLoc%i1))// &
               ", i2="//trim(Num2LStr(MeshLoc%i2))// &
               ", i3="//trim(Num2LStr(MeshLoc%i3))
      return
   end if
end subroutine


function FAST_InputFieldName(ModData, DL) result(Name)
   type(ModDataType), intent(in) :: ModData
   type(DatLoc), intent(in)      :: DL
   character(42)                 :: Name, tmp
   select case (ModData%ID)
   case (Module_AD)
      Name = trim(ModData%Abbr)//"%u%rotors("//trim(Num2LStr(ModData%Ins))//")"
      select case (DL%Num)
      case (1:)
         tmp = AD_InputFieldName(DL)
         Name = trim(Name)//tmp(2:)
      case (AD_u_HWindSpeed)
         Name = 'AD%u%HWindSpeed (Ext)'
      case (AD_u_PLExp)
         Name = 'AD%u%PLExp (Ext)'
      case (AD_u_PropagationDir)
         Name = 'AD%u%PropagationDir (Ext)'
      end select
   case (Module_ADsk)
      Name = trim(ModData%Abbr)//"%"//ADsk_InputFieldName(DL)
   case (Module_BD)
      Name = trim(ModData%Abbr)//"("//trim(Num2LStr(ModData%Ins))//")%"//BD_InputFieldName(DL)
   case (Module_ED)
      select case (DL%Num)
      case (1:)
         Name = trim(ModData%Abbr)//"("//trim(Num2LStr(ModData%Ins))//")%"//ED_InputFieldName(DL)
      case (ED_u_BlPitchComC)
         Name = 'ED('//trim(Num2LStr(ModData%Ins))//')%u%BlPitchComC (Ext)'
      end select
   case (Module_SED)
      Name = trim(ModData%Abbr)//"%"//SED_InputFieldName(DL)
   case (Module_RD)
      Name = trim(ModData%Abbr)//"%"//RD_InputFieldName(DL)
   case (Module_ExtInfw)
      Name = trim(ModData%Abbr)//"%"//ExtInfw_InputFieldName(DL)
   case (Module_ExtLd)
      Name = trim(ModData%Abbr)//"%"//ExtLd_InputFieldName(DL)
   case (Module_ExtPtfm)
      Name = trim(ModData%Abbr)//"%"//ExtPtfm_InputFieldName(DL)
   case (Module_FEAM)
      Name = trim(ModData%Abbr)//"%"//FEAM_InputFieldName(DL)
   case (Module_HD)
      select case (DL%Num)
      case (1:)
         Name = trim(ModData%Abbr)//"%"//HydroDyn_InputFieldName(DL)
      case (HydroDyn_u_WaveElev0)
         Name = 'HD%u%WaveElev0 (Ext)'
      case (HydroDyn_u_HWindSpeed)
         Name = 'HD%u%HWindSpeed (Ext)'
      case (HydroDyn_u_PLexp)
         Name = 'HD%u%PLexp (Ext)'
      case (HydroDyn_u_PropagationDir)
         Name = 'HD%u%PropagationDir (Ext)'
      end select
   case (Module_IceD)
      Name = trim(ModData%Abbr)//"("//trim(Num2LStr(ModData%Ins))//")%"//IceD_InputFieldName(DL)
   case (Module_IceF)
      Name = trim(ModData%Abbr)//"%"//IceFloe_InputFieldName(DL)
   case (Module_IfW)
      select case (DL%Num)
      case (1:)
         Name = trim(ModData%Abbr)//"%"//InflowWind_InputFieldName(DL)
      case (InflowWind_u_HWindSpeed)
         Name = 'IfW%u%HWindSpeed (Ext)'
      case (InflowWind_u_PLexp)
         Name = 'IfW%u%PLexp (Ext)'
      case (InflowWind_u_PropagationDir)
         Name = 'IfW%u%PropagationDir (Ext)'
      end select
   case (Module_MAP)
      Name = trim(ModData%Abbr)//"%"//MAP_InputFieldName(DL)
   case (Module_MD)
      Name = trim(ModData%Abbr)//"%"//MD_InputFieldName(DL)
   case (Module_Orca)
      Name = trim(ModData%Abbr)//"%"//Orca_InputFieldName(DL)
   case (Module_SD)
      Name = trim(ModData%Abbr)//"%"//SD_InputFieldName(DL)
   case (Module_SeaSt)
      select case (DL%Num)
      case (1:)
         Name = trim(ModData%Abbr)//"%"//SeaSt_InputFieldName(DL)
      case (SeaSt_u_WaveElev0)
         Name = 'SeaSt%u%WaveElev0 (Ext)'
      end select
   case (Module_SlD)
      Name = trim(ModData%Abbr)//"%"//SlD_InputFieldName(DL)
   case (Module_SrvD)
      Name = trim(ModData%Abbr)//"("//trim(Num2LStr(ModData%Ins))//")%"//SrvD_InputFieldName(DL)
   case default
      Name = "Unknown field "//Num2LStr(DL%Num)//" in "//ModData%Abbr
   end select
end function


function FAST_OutputFieldName(ModData, DL) result(Name)
   type(ModDataType), intent(in)    :: ModData
   type(DatLoc), intent(in)         :: DL
   character(42)                    :: Name, tmp
   select case (ModData%ID)
   case (Module_AD)
      tmp = AD_OutputFieldName(DL)
      Name = trim(ModData%Abbr)//"%y%rotors("//trim(Num2LStr(ModData%Ins))//")"//tmp(2:)
   case (Module_ADsk)
      Name = trim(ModData%Abbr)//"%"//ADsk_OutputFieldName(DL)
   case (Module_BD)
      Name = trim(ModData%Abbr)//"("//trim(Num2LStr(ModData%Ins))//")%"//BD_OutputFieldName(DL)
   case (Module_ED)
      Name = trim(ModData%Abbr)//"("//trim(Num2LStr(ModData%Ins))//")%"//ED_OutputFieldName(DL)
   case (Module_SED)
      Name = trim(ModData%Abbr)//"%"//SED_OutputFieldName(DL)
   case (Module_RD)
      Name = trim(ModData%Abbr)//"%"//RD_OutputFieldName(DL)
   case (Module_ExtInfw)
      Name = trim(ModData%Abbr)//"%"//ExtInfw_OutputFieldName(DL)
   case (Module_ExtLd)
      Name = trim(ModData%Abbr)//"%"//ExtLd_OutputFieldName(DL)
   case (Module_ExtPtfm)
      Name = trim(ModData%Abbr)//"%"//ExtPtfm_OutputFieldName(DL)
   case (Module_FEAM)
      Name = trim(ModData%Abbr)//"%"//FEAM_OutputFieldName(DL)
   case (Module_HD)
      Name = trim(ModData%Abbr)//"%"//HydroDyn_OutputFieldName(DL)
   case (Module_IceD)
      Name = trim(ModData%Abbr)//"("//trim(Num2LStr(ModData%Ins))//")%"//IceD_OutputFieldName(DL)
   case (Module_IceF)
      Name = trim(ModData%Abbr)//"%"//IceFloe_OutputFieldName(DL)
   case (Module_IfW)
      select case (DL%Num)
      case (1:)
         Name = trim(ModData%Abbr)//"%"//InflowWind_OutputFieldName(DL)
      case (InflowWind_y_HWindSpeed)
         Name = 'IfW%y%HWindSpeed (Ext)'
      case (InflowWind_y_PLexp)
         Name = 'IfW%y%PLexp (Ext)'
      case (InflowWind_y_PropagationDir)
         Name = 'IfW%y%PropagationDir (Ext)'
      end select
   case (Module_MAP)
      Name = trim(ModData%Abbr)//"%"//MAP_OutputFieldName(DL)
   case (Module_MD)
      Name = trim(ModData%Abbr)//"%"//MD_OutputFieldName(DL)
   case (Module_Orca)
      Name = trim(ModData%Abbr)//"%"//Orca_OutputFieldName(DL)
   case (Module_SD)
      Name = trim(ModData%Abbr)//"%"//SD_OutputFieldName(DL)
   case (Module_SeaSt)
      select case (DL%Num)
      case (1:)
         Name = trim(ModData%Abbr)//"%"//SeaSt_OutputFieldName(DL)
      case (SeaSt_y_WaveElev0)
         Name = 'SeaSt%y%WaveElev0 (Ext)'
      end select
   case (Module_SlD)
      Name = trim(ModData%Abbr)//"%"//SlD_OutputFieldName(DL)
   case (Module_SrvD)
      Name = trim(ModData%Abbr)//"("//trim(Num2LStr(ModData%Ins))//")%"//SrvD_OutputFieldName(DL)
   case default
      Name = "Unknown field "//Num2LStr(DL%Num)//" in "//ModData%Abbr
   end select
end function


subroutine FAST_InitMappings(Mappings, Mods, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable, intent(out)        :: Mappings(:)
   type(ModDataType), intent(inout)                   :: Mods(:)     !< Module data
   type(FAST_TurbineType), intent(inout)              :: Turbine     !< Turbine type
   integer(IntKi), intent(out)                        :: ErrStat
   character(*), intent(out)                          :: ErrMsg

   character(*), parameter          :: RoutineName = 'FAST_InitMappings'
   integer(IntKi)                   :: ErrStat2
   character(ErrMsgLen)             :: ErrMsg2
   integer(IntKi)                   :: i, j, k
   integer(IntKi)                   :: iMap, ModIns, iModIn, iModSrc, iModDst
   type(MappingType), allocatable   :: MappingsTmp(:)
   integer(IntKi), parameter        :: MappingTypeOrder(*) = [Map_MotionMesh, Map_LoadMesh, Map_Variable, Map_Custom]
   ! Free-form input format: connection table of the model
   character(128), allocatable      :: FlexTopo_ConnUsed(:,:)  ! (3, number of connections): source port, destination port, kind
   integer(IntKi), allocatable      :: FlexTopo_ModIDs(:)      ! IDs of the modules wired by the connection table
   logical                          :: FlexTopo_Active

   ErrStat = ErrID_None
   ErrMsg = ''

   !----------------------------------------------------------------------------
   ! Define mesh mappings between modules
   !----------------------------------------------------------------------------

   ! Define a list of all possible module mesh mappings between modules
   allocate (MappingsTmp(0), stat=ErrStat2)
   if (ErrStat2 /= 0) then
      call SetErrStat(ErrID_Fatal, "Error allocating temporary mappings", ErrStat, ErrMsg, RoutineName)
      return
   end if

   ! With the free-form input format, the connection table of the primary input file wires the modules
   select case (Turbine%p_FAST%InputFormat)
   case (InputFormat_Standard)
      FlexTopo_Active = .false.
   case (InputFormat_FreeForm)
      FlexTopo_Active = .true.
   case default
      call SetErrStat(ErrID_Fatal, 'Unknown InputFormat of the primary input file.', ErrStat, ErrMsg, RoutineName)
      return
   end select
   if (FlexTopo_Active) call FlexTopo_UseFstTable(Turbine%p_FAST, Mods, FlexTopo_ConnUsed, FlexTopo_ModIDs)

   ! Loop through destination modules
   do iModDst = 1, size(Mods)

      ! Add mappings within module
      select case (Mods(iModDst)%ID)
      case (Module_ED)

         call MapCustom(MappingsTmp, Custom_ED_Tower_Damping, Mods(iModDst), Mods(iModDst), &
                        DstDL=DatLoc(ED_u_TowerPtLoads), &
                        Active=Turbine%p_FAST%CalcSteady)
         
         do i = 1, Turbine%ED%p(Mods(iModDst)%Ins)%NumBl
            call MapCustom(MappingsTmp, Custom_ED_Blade_Damping, Mods(iModDst), Mods(iModDst), &
                           i=i, DstDL=DatLoc(ED_u_BladePtLoads, i) ,&
                           Active=Turbine%p_FAST%CalcSteady .and. (.not. Turbine%ED%p(Mods(iModDst)%Ins)%BD4Blades))
         end do

         ! If FAST.Farm integration enabled and substructure is not modeled with SubDyn
         if (Turbine%p_FAST%FarmIntegration .and. (Turbine%p_FAST%CompSub /= Module_SD)) then

            ! Copy ED platform load mesh to substructure loads mesh
            call MeshCopy(Turbine%ED%Input(INPUT_CURR, Mods(iModDst)%Ins)%PlatformPtMesh, &
                          Turbine%m_Glue%Ext%SubstructureLoadsFF, &
                          MESH_NEWCOPY, ErrStat2, ErrMsg2); if(Failed()) return
            Turbine%m_Glue%Ext%SubstructureLoadsFF%Force = 0.0_ReKi
            Turbine%m_Glue%Ext%SubstructureLoadsFF%Moment = 0.0_ReKi

            call MapCustom(MappingsTmp, Custom_FF_to_ED, Mods(iModDst), Mods(iModDst))

         end if
                        
      case (Module_BD)

         call MapCustom(MappingsTmp, Custom_BD_Blade_Damping, Mods(iModDst), Mods(iModDst), &
                        DstDL=DatLoc(BD_u_PointLoad), &
                        Active=Turbine%p_FAST%CalcSteady .and. (Mods(iModDst)%iRotor > 0))   ! a blade of a rotor

      case (Module_SD)

         ! If FAST.Farm integration enabled
         if (Turbine%p_FAST%FarmIntegration) then

            ! Copy SD platform load mesh to substructure loads mesh
            call MeshCopy(Turbine%SD%Input(INPUT_CURR, Mods(iModDst)%Ins)%LMesh, &
                          Turbine%m_Glue%Ext%SubstructureLoadsFF, &
                          MESH_NEWCOPY, ErrStat2, ErrMsg2); if(Failed()) return
            Turbine%m_Glue%Ext%SubstructureLoadsFF%Force = 0.0_ReKi
            Turbine%m_Glue%Ext%SubstructureLoadsFF%Moment = 0.0_ReKi

            call MapCustom(MappingsTmp, Custom_FF_to_SD, Mods(iModDst), Mods(iModDst))

         end if

      end select

      ! Loop through source modules
      do iModSrc = 1, size(Mods)

         ! Skip module combinations that aren't shared across rotors or
         ! aren't in the same rotor
         if ((Mods(iModSrc)%iRotor /= 0) .and. (Mods(iModDst)%iRotor /= 0) .and. &
             (Mods(iModSrc)%iRotor /= Mods(iModDst)%iRotor)) cycle

         ! Free-form input format: modules named in the connection table are wired by the table only
         ! (their mesh mappings are suppressed; their variable and custom mappings are still made by the rules)
         Turbine%m_FAST%FlexSuppressMesh = .false.
         if (FlexTopo_Active) Turbine%m_FAST%FlexSuppressMesh = any(FlexTopo_ModIDs == Mods(iModSrc)%ID) .and. any(FlexTopo_ModIDs == Mods(iModDst)%ID)

         ! Switch by destination module (inputs)
         select case (Mods(iModDst)%ID)
         case (Module_AD)
            call InitMappings_AD(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_ADsk)
            call InitMappings_ADsk(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_BD)
            call InitMappings_BD(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_ED)
            call InitMappings_ED(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_SED)
            call InitMappings_SED(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_RD)
            call InitMappings_RD(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_ExtInfw)
            call InitMappings_ExtInfw(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_ExtLd)
            call InitMappings_ExtLd(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_ExtPtfm)
            call InitMappings_ExtPtfm(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_FEAM)
            call InitMappings_FEAM(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_HD)
            call InitMappings_HD(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_IceD)
            call InitMappings_IceD(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_IceF)
            call InitMappings_IceF(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_IfW)
            call InitMappings_IfW(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_MAP)
            call InitMappings_MAP(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_MD)
            call InitMappings_MD(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_Orca)
            call InitMappings_Orca(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_SD)
            call InitMappings_SD(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_SeaSt)
            call InitMappings_SeaSt(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_SlD)
            call InitMappings_SlD(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         case (Module_SrvD)
            call InitMappings_SrvD(MappingsTmp, Mods(iModSrc), Mods(iModDst), Turbine, ErrStat2, ErrMsg2)
         end select
         Turbine%m_FAST%FlexSuppressMesh = .false.
         if (Failed()) return
      end do
   end do

   ! Free-form input format: add the mappings of the connection table
   if (FlexTopo_Active) then
      call FlexTopo_AddMappings(MappingsTmp, Mods, Turbine, FlexTopo_ConnUsed, ErrStat2, ErrMsg2)
      if (Failed()) return
   end if

   !----------------------------------------------------------------------------
   ! Reorder mappings to be Motion, Load, Variable, Custom
   !----------------------------------------------------------------------------

   allocate(Mappings(size(MappingsTmp)), stat=ErrStat2)
   if (ErrStat2 /= 0) then
      call SetErrStat(ErrID_Fatal, "Error allocating mappings", ErrStat, ErrMsg, RoutineName)
      return
   end if

   ! Loop through MappingTypeOrder and copy mesh to Mappings array if it matches the type
   k = 0
   do i = 1, size(MappingTypeOrder)
      if (FlexTopo_Active .and. (MappingTypeOrder(i) == Map_MotionMesh .or. MappingTypeOrder(i) == Map_LoadMesh)) then
         ! Free-form input format: mesh mappings ordered by destination module, then source module, as the
         ! rule-based loop creates them, so that the results do not depend on the order of the lines in the table
         do iModDst = 1, size(Mods)
            do iModSrc = 1, size(Mods)
               do j = 1, size(MappingsTmp)
                  if (MappingsTmp(j)%MapType /= MappingTypeOrder(i)) cycle
                  if (MappingsTmp(j)%iModDst /= iModDst .or. MappingsTmp(j)%iModSrc /= iModSrc) cycle
                  k = k + 1
                  call Glue_CopyMappingType(MappingsTmp(j), Mappings(k), MESH_NEWCOPY, ErrStat2, ErrMsg2)
                  if (Failed()) return
               end do
            end do
         end do
         cycle
      end if
      do j = 1, size(MappingsTmp)
         if (MappingsTmp(j)%MapType == MappingTypeOrder(i)) then
            k = k + 1
            call Glue_CopyMappingType(MappingsTmp(j), Mappings(k), MESH_NEWCOPY, ErrStat2, ErrMsg2)
            if (Failed()) return
         end if
      end do
   end do

   ! Destroy temporary mappings
   do i = 1, size(MappingsTmp)
      call Glue_DestroyMappingType(MappingsTmp(i), ErrStat2, ErrMsg2)
      if (Failed()) return
   end do

   ! Write the mesh wiring of this model as a connection table (<RootName>.wiring.flex), with the summary file only
   ! (SumPrint), so that production runs do not each leave one behind
   if (Turbine%p_FAST%SumPrint) then
      call FlexTopo_WriteWiring(trim(Turbine%p_FAST%OutFileRoot)//'.wiring.flex', Mappings, Mods, ErrStat2, ErrMsg2)
      if (Failed()) return
   end if

   !----------------------------------------------------------------------------
   ! Initialize mappings used to apply damping
   !----------------------------------------------------------------------------

   ! Loop through mappings
   do i = 1, size(Mappings)
      associate(Mapping => Mappings(i))

         ! Select based on mapping description
         select case (Mapping%Desc)
         case (Custom_ED_Tower_Damping)

            ! Create temporary motion mesh as cousin of load mesh, to compute get
            ! velocities at load locations for computing damping forces
            call MeshCopy(SrcMesh=Turbine%ED%Input(INPUT_CURR, Mapping%DstIns)%TowerPtLoads, &
                          DestMesh=Mapping%TmpMotionMesh, &
                          CtrlCode=MESH_COUSIN, &
                          IOS=COMPONENT_OUTPUT, &
                          TranslationDisp=.true., &
                          TranslationVel=.true., &
                          ErrStat=ErrStat2, &
                          ErrMess=ErrMsg2)
            if (Failed()) return

            ! Create motion mapping from original motion mesh to temporary motion mesh
            call MeshMapCreate(Turbine%ED%y(Mapping%DstIns)%TowerLn2Mesh, Mapping%TmpMotionMesh, Mapping%MeshMap, ErrStat2, ErrMsg2)
            if (Failed()) return

            ! Determine mesh transfer type and save to mapping
            Mapping%XfrType = MeshTransferType(Turbine%ED%y(Mapping%DstIns)%TowerLn2Mesh, Mapping%TmpMotionMesh)

         case (Custom_ED_Blade_Damping)

            ! Create temporary motion mesh as cousin of load mesh, to compute get
            ! velocities at load locations for computing damping forces
            call MeshCopy(SrcMesh=Turbine%ED%Input(INPUT_CURR, Mapping%DstIns)%BladePtLoads(Mapping%i), &
                          DestMesh=Mapping%TmpMotionMesh, &
                          CtrlCode=MESH_COUSIN, &
                          IOS=COMPONENT_OUTPUT, &
                          TranslationDisp=.true., &
                          TranslationVel=.true., &
                          ErrStat=ErrStat2, &
                          ErrMess=ErrMsg2)
            if (Failed()) return

            ! Create motion mapping from original motion mesh to temporary motion mesh
            call MeshMapCreate(Turbine%ED%y(Mapping%DstIns)%BladeLn2Mesh(Mapping%i), Mapping%TmpMotionMesh, Mapping%MeshMap, ErrStat2, ErrMsg2)
            if (Failed()) return

            ! Determine mesh transfer type and save to mapping
            Mapping%XfrType = MeshTransferType(Turbine%ED%y(Mapping%DstIns)%BladeLn2Mesh(Mapping%i), Mapping%TmpMotionMesh)

         case (Custom_BD_Blade_Damping)

            ! Create temporary motion mesh as cousin of load mesh, to compute get
            ! velocities at load locations for computing damping forces
            call MeshCopy(SrcMesh=Turbine%BD%Input(INPUT_CURR, Mapping%DstIns)%PointLoad, &
                          DestMesh=Mapping%TmpMotionMesh, &
                          CtrlCode=MESH_COUSIN, &
                          IOS=COMPONENT_OUTPUT, &
                          TranslationDisp=.true., &
                          TranslationVel=.true., &
                          ErrStat=ErrStat2, &
                          ErrMess=ErrMsg2)
            if (Failed()) return

            ! Create motion mapping from original motion mesh to temporary motion mesh
            call MeshMapCreate(Turbine%BD%y(Mapping%DstIns)%BldMotion, Mapping%TmpMotionMesh, Mapping%MeshMap, ErrStat2, ErrMsg2)
            if (Failed()) return

            ! Determine mesh transfer type and save to mapping
            Mapping%XfrType = MeshTransferType(Turbine%BD%y(Mapping%DstIns)%BldMotion, Mapping%TmpMotionMesh)

         end select
      end associate
   end do

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


!> Free-form primary input file: read the MODULES and CONNECTIONS tables into the glue-code parameters (p%FlexInst and
!! p%FlexConn). The file is positioned at the MODULES section header.
!!
!!     ---------------------- MODULES ----------------
!!     5   NumModules
!!     Name    Type        InputFile       Options
!!     (-)     (-)         (-)             (-)
!!     Tower   ElastoDyn   "ed.dat"
!!     Ctrl    ServoDyn    "srvd.dat"      Tower
!!     ---------------------- CONNECTIONS ------------
!!     2   NumConnections
!!     Tower.BladeRoot(1)  <->  Bld1.Root
!!
!! Instances are numbered within their module type in the order of the rows, except ServoDyn, which takes the number of the
!! ElastoDyn instance named in its options.
!!
!! Each row of the connection table is one connection between two ports, written <left port> <arrow> <right port>.
!! A port is written <instance name>.<port name>, or <instance name>.<port name>(<number>) for a numbered port such as
!! BladeRoot(2) or TP(1). A numbered port is always written with its number and any other port without one, so that a
!! port is written in one way only. The left port supplies motion and
!! receives loads; the right port receives motion and returns loads. The arrow says what the connection transfers:
!!    <->   motion from left to right and loads from right to left
!!    ->    motion from left to right only
!!    <-    loads from right to left only
!! A row that cannot create what its arrow says (a port without loads, a mesh that does not exist in the model) is an error.
!!
!! Everything that can be checked from the two tables alone is checked here, once: the instance names, the module types,
!! the option words, the port names of each module type, the port numbers as whole numbers, and ports that are used twice.
!! Each connection is stored with its two ports resolved (row of the module table, port name, port number) and in a
!! canonical text form (module abbreviation, instance number, port, number), which the later lookups compare. Whether a
!! port number exists in the model is checked when its module has been initialized (FlexTopo_CheckPorts).
!> Read one row of a table into Line. TooLong is true if the row does not fit Line and the part that does not fit holds
!! anything but blanks or the rest of a comment; such a row must be refused, because its end would be dropped unnoticed.
subroutine FlexTopo_ReadRow(UnIn, Line, TooLong, ios)
   integer(IntKi), intent(in)    :: UnIn
   character(*), intent(out)     :: Line
   logical, intent(out)          :: TooLong
   integer(IntKi), intent(out)   :: ios      !< 0 if a row was read
   character(1)                  :: c
   TooLong = .false.
   Line = ''
   ! Read without advancing: the end of the record is reported if the row fits Line
   read (UnIn, '(A)', advance='no', iostat=ios) Line
   if (ios == 0) then
      ! Line is full and the record goes on: read the rest of it, one character at a time
      do
         read (UnIn, '(A)', advance='no', iostat=ios) c
         if (ios /= 0) exit
         if (c /= ' ' .and. c /= achar(9) .and. c /= achar(13)) TooLong = .true.
      end do
      ! The rest is part of a comment if the comment mark is in the part that was kept
      if (index(Line, '!') > 0) TooLong = .false.
   end if
   if (is_iostat_eor(ios)) ios = 0
end subroutine


subroutine FlexTopo_ReadFstTables(p, UnIn, InputFile, PriPath, UnEc, ErrStat, ErrMsg)
   type(FAST_ParameterType), intent(inout) :: p       !< glue-code parameters; the tables are stored in p%FlexInst and p%FlexConn
   integer(IntKi), intent(in)    :: UnIn, UnEc
   character(*), intent(in)      :: InputFile, PriPath
   integer(IntKi), intent(out)   :: ErrStat
   character(*), intent(out)     :: ErrMsg

   character(*), parameter    :: RoutineName = 'FlexTopo_ReadFstTables'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: i, j, k, n, nWords, ios, nConn, nVal, kAt
   character(FlexRowLen)      :: Line
   character(FlexRowLen), allocatable :: Words(:)   ! as long as the row: no word of a row can be cut off
   character(64)              :: TypeUC, Key
   integer(IntKi)             :: nArrow
   logical                    :: Twice, IsOpt, HasAt, HasRot, TooLong
   real(ReKi)                 :: Val

   ErrStat = ErrID_None
   ErrMsg = ''
   if (allocated(p%FlexInst)) deallocate (p%FlexInst)
   if (allocated(p%FlexConn)) deallocate (p%FlexConn)

   call ReadCom(UnIn, InputFile, 'Section Header: Modules', ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   call ReadVar(UnIn, InputFile, n, "NumModules", "Number of module instances (-)", ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   call ReadCom(UnIn, InputFile, 'Module table: column names', ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   call ReadCom(UnIn, InputFile, 'Module table: column units', ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   if (n < 1) then
      call SetErrStat(ErrID_Fatal, 'NumModules must be 1 or more', ErrStat, ErrMsg, RoutineName)
      return
   end if
   allocate (p%FlexInst(n), stat=ErrStat2)
   if (ErrStat2 == 0) allocate (Words(3 + FlexInstMaxOpt + 1), stat=ErrStat2)
   if (ErrStat2 /= 0) then
      call SetErrStat(ErrID_Fatal, 'Error allocating the module table', ErrStat, ErrMsg, RoutineName)
      return
   end if

   do i = 1, n
      call FlexTopo_ReadRow(UnIn, Line, TooLong, ios)
      if (ios /= 0) then
         call SetErrStat(ErrID_Fatal, 'Error reading row '//trim(Num2LStr(i))//' of the module table', ErrStat, ErrMsg, RoutineName)
         return
      end if
      if (UnEc > 0) write (UnEc, '(A)') trim(Line)
      k = index(Line, '!')
      if (k > 0) Line(k:) = ''
      ! A row that does not fit the buffer is an error; without the check its end would be dropped unnoticed
      if (TooLong .or. len_trim(Line) == len(Line)) then
         call SetErrStat(ErrID_Fatal, 'Row '//trim(Num2LStr(i))//' of the module table is longer than '// &
                         trim(Num2LStr(len(Line) - 1))//' characters', ErrStat, ErrMsg, RoutineName)
         return
      end if
      ! Words of the row; a file name in quotes is one word, also with blanks in it
      Words = ''
      call GetWords(Line, Words, size(Words), IgnoreQuotes=.false.)
      nWords = 0
      do j = 1, size(Words)
         if (len_trim(Words(j)) > 0) nWords = j
      end do
      if (nWords < 3) then
         call SetErrStat(ErrID_Fatal, 'Row '//trim(Num2LStr(i))//' of the module table must hold a name, a module type '// &
                         'and an input file: '//trim(Line), ErrStat, ErrMsg, RoutineName)
         return
      end if
      if (nWords > 3 + FlexInstMaxOpt) then
         call SetErrStat(ErrID_Fatal, 'Row '//trim(Num2LStr(i))//' of the module table has more than '//trim(Num2LStr(FlexInstMaxOpt))// &
                         ' option words: '//trim(Line), ErrStat, ErrMsg, RoutineName)
         return
      end if
      if (len_trim(Words(1)) > len(p%FlexInst(i)%Name)) then
         call SetErrStat(ErrID_Fatal, 'Row '//trim(Num2LStr(i))//' of the module table: the name is longer than '// &
                         trim(Num2LStr(len(p%FlexInst(i)%Name)))//' characters', ErrStat, ErrMsg, RoutineName)
         return
      end if
      p%FlexInst(i)%Name = Words(1)
      p%FlexInst(i)%InsSD = 0
      p%FlexInst(i)%InsMD = 0
      TypeUC = Words(2)
      call Conv2UC(TypeUC)
      select case (trim(TypeUC))
      case ('ELASTODYN');        p%FlexInst(i)%ModID = Module_ED
      case ('BEAMDYN');          p%FlexInst(i)%ModID = Module_BD
      case ('AERODYN');          p%FlexInst(i)%ModID = Module_AD
      case ('INFLOWWIND');       p%FlexInst(i)%ModID = Module_IfW
      case ('SERVODYN');         p%FlexInst(i)%ModID = Module_SrvD
      case ('SEASTATE');         p%FlexInst(i)%ModID = Module_SeaSt
      case ('HYDRODYN');         p%FlexInst(i)%ModID = Module_HD
      case ('SUBDYN');           p%FlexInst(i)%ModID = Module_SD
      case ('MOORDYN');          p%FlexInst(i)%ModID = Module_MD
      case ('MAP');              p%FlexInst(i)%ModID = Module_MAP
      case ('ICEFLOE');          p%FlexInst(i)%ModID = Module_IceF
      case ('ICEDYN');           p%FlexInst(i)%ModID = Module_IceD
      case ('SOILDYN');          p%FlexInst(i)%ModID = Module_SlD
      case ('EXTPTFM');          p%FlexInst(i)%ModID = Module_ExtPtfm
      case ('RIGIDDYN');         p%FlexInst(i)%ModID = Module_RD
      case ('AERODISK');         p%FlexInst(i)%ModID = Module_ADsk
      case ('FEAMOORING', 'ORCAFLEX', 'SIMPLEELASTODYN')
         ! Module types of the Standard format that the free-form format does not support
         call SetErrStat(ErrID_Fatal, 'Module instance "'//trim(Words(1))//'": module type "'//trim(Words(2))// &
                         '" is not supported by the free-form input format; use the Standard format.', ErrStat, ErrMsg, RoutineName)
         return
      case default
         call SetErrStat(ErrID_Fatal, 'Unknown module type "'//trim(Words(2))//'" for module instance "'// &
                         trim(Words(1))//'"', ErrStat, ErrMsg, RoutineName)
         return
      end select
      do j = 1, i - 1
         if (FlexTopo_Norm(p%FlexInst(j)%Name) == FlexTopo_Norm(p%FlexInst(i)%Name)) then
            call SetErrStat(ErrID_Fatal, 'Module instance name "'//trim(Words(1))//'" is used twice', ErrStat, ErrMsg, RoutineName)
            return
         end if
      end do
      if (len_trim(Words(3)) > len(p%FlexInst(i)%File)) then
         call SetErrStat(ErrID_Fatal, 'Module instance "'//trim(Words(1))//'": the path of its input file is longer than '// &
                         trim(Num2LStr(len(p%FlexInst(i)%File)))//' characters', ErrStat, ErrMsg, RoutineName)
         return
      end if
      p%FlexInst(i)%File = Words(3)
      if (PathIsRelative(p%FlexInst(i)%File)) then
         if (len_trim(PriPath) + len_trim(Words(3)) > len(p%FlexInst(i)%File)) then
            call SetErrStat(ErrID_Fatal, 'Module instance "'//trim(Words(1))//'": the path of its input file, with the folder of the '// &
                            'primary input file in front, is longer than '//trim(Num2LStr(len(p%FlexInst(i)%File)))//' characters', &
                            ErrStat, ErrMsg, RoutineName)
            return
         end if
         p%FlexInst(i)%File = trim(PriPath)//trim(p%FlexInst(i)%File)
      end if
      p%FlexInst(i)%nOpt = nWords - 3
      p%FlexInst(i)%Opt = ''
      do j = 1, p%FlexInst(i)%nOpt
         if (len_trim(Words(3 + j)) > len(p%FlexInst(i)%Opt(j))) then
            call SetErrStat(ErrID_Fatal, 'Module instance "'//trim(Words(1))//'": option word '//trim(Num2LStr(j))//' is longer than '// &
                            trim(Num2LStr(len(p%FlexInst(i)%Opt(j))))//' characters', ErrStat, ErrMsg, RoutineName)
            return
         end if
         p%FlexInst(i)%Opt(j) = Words(3 + j)
      end do
      p%FlexInst(i)%Ins = count(p%FlexInst(1:i)%ModID == p%FlexInst(i)%ModID)
   end do

   ! Option words of each row. They are checked here, so that the code that uses them finds them well formed:
   !    ElastoDyn    Mirror
   !    BeamDyn      at x y z      rot roll pitch yaw (with "at")
   !    AeroDyn      at x y z      LiftingLine
   !    SubDyn       at(k) x y z   (reference point of transition piece k; each k once)
   !    ServoDyn     names of the module instances it acts on (checked below)
   !    any module   Reseed, NoInitPose (for testing the second pass of the initialization)
   do i = 1, n
      if (p%FlexInst(i)%ModID == Module_SrvD) cycle
      HasAt = .false.
      HasRot = .false.
      j = 1
      do while (j <= p%FlexInst(i)%nOpt)
         Key = p%FlexInst(i)%Opt(j)
         call Conv2UC(Key)
         nVal = 0
         IsOpt = .false.
         kAt = FlexTopo_AtNumber(p%FlexInst(i)%Opt(j))
         if (kAt > 0) Key = 'AT(K)'
         select case (trim(Key))
         case ('AT(K)')
            IsOpt = p%FlexInst(i)%ModID == Module_SD .and. kAt > 0
            nVal = 3
            do k = 1, j - 1
               if (IsOpt .and. FlexTopo_AtNumber(p%FlexInst(i)%Opt(k)) == kAt) then
                  call SetErrStat(ErrID_Fatal, 'Module instance "'//trim(p%FlexInst(i)%Name)//'": option "'// &
                                  trim(p%FlexInst(i)%Opt(j))//'" is given twice', ErrStat, ErrMsg, RoutineName)
                  return
               end if
            end do
         case ('RESEED', 'NOINITPOSE')
            IsOpt = .true.
         case ('MIRROR')
            IsOpt = p%FlexInst(i)%ModID == Module_ED
         case ('LIFTINGLINE')
            IsOpt = p%FlexInst(i)%ModID == Module_AD
         case ('AT')
            IsOpt = p%FlexInst(i)%ModID == Module_BD .or. p%FlexInst(i)%ModID == Module_AD
            nVal = 3
            HasAt = .true.
         case ('ROT')
            IsOpt = p%FlexInst(i)%ModID == Module_BD
            nVal = 3
            HasRot = .true.
         end select
         if (.not. IsOpt .and. p%FlexInst(i)%ModID == Module_SD .and. trim(Key) == 'AT') then
            call SetErrStat(ErrID_Fatal, 'Module instance "'//trim(p%FlexInst(i)%Name)//'": a SubDyn row gives a reference '// &
                            'position with the number of the transition piece, "at(k) x y z"', ErrStat, ErrMsg, RoutineName)
            return
         end if
         if (.not. IsOpt) then
            call SetErrStat(ErrID_Fatal, 'Module instance "'//trim(p%FlexInst(i)%Name)//'": "'//trim(p%FlexInst(i)%Opt(j))// &
                            '" is not an option of a module of this type', ErrStat, ErrMsg, RoutineName)
            return
         end if
         do k = 1, nVal
            ! A complete number is required: a list-directed read alone also accepts "/" and reads nothing
            ios = 1
            if (j + k <= p%FlexInst(i)%nOpt) then
               if (verify(trim(p%FlexInst(i)%Opt(j + k)), '0123456789+-.eEdD') == 0) &
                  read (p%FlexInst(i)%Opt(j + k), *, iostat=ios) Val
            end if
            if (ios /= 0) then
               call SetErrStat(ErrID_Fatal, 'Module instance "'//trim(p%FlexInst(i)%Name)//'": option "'//trim(p%FlexInst(i)%Opt(j))// &
                               '" must be followed by three numbers', ErrStat, ErrMsg, RoutineName)
               return
            end if
         end do
         j = j + 1 + nVal
      end do
      if (HasRot .and. .not. HasAt) then
         call SetErrStat(ErrID_Fatal, 'Module instance "'//trim(p%FlexInst(i)%Name)//'": option "rot" needs option "at"', &
                         ErrStat, ErrMsg, RoutineName)
         return
      end if
   end do

   ! A ServoDyn row names the instances it acts on: its ElastoDyn instance, whose number it takes, and optionally one
   ! SubDyn instance (substructure structural control and cable control) and one MoorDyn instance (cable control).
   ! Nothing is assumed for an instance that is not named.
   do i = 1, n
      if (p%FlexInst(i)%ModID /= Module_SrvD) cycle
      p%FlexInst(i)%Ins = 0
      do j = 1, p%FlexInst(i)%nOpt
         k = FlexTopo_FindInst(p, p%FlexInst(i)%Opt(j))
         if (k == 0) then
            call SetErrStat(ErrID_Fatal, 'ServoDyn instance "'//trim(p%FlexInst(i)%Name)//'": "'//trim(p%FlexInst(i)%Opt(j))// &
                            '" is not the name of a module instance', ErrStat, ErrMsg, RoutineName)
            return
         end if
         Twice = .false.
         select case (p%FlexInst(k)%ModID)
         case (Module_ED)
            Twice = p%FlexInst(i)%Ins /= 0
            p%FlexInst(i)%Ins = p%FlexInst(k)%Ins
         case (Module_SD)
            Twice = p%FlexInst(i)%InsSD /= 0
            p%FlexInst(i)%InsSD = p%FlexInst(k)%Ins
         case (Module_MD)
            Twice = p%FlexInst(i)%InsMD /= 0
            p%FlexInst(i)%InsMD = p%FlexInst(k)%Ins
         case default
            call SetErrStat(ErrID_Fatal, 'ServoDyn instance "'//trim(p%FlexInst(i)%Name)//'" names "'//trim(p%FlexInst(k)%Name)// &
                            '"; it can name an ElastoDyn, a SubDyn and a MoorDyn instance only', &
                            ErrStat, ErrMsg, RoutineName)
            return
         end select
         if (Twice) then
            call SetErrStat(ErrID_Fatal, 'ServoDyn instance "'//trim(p%FlexInst(i)%Name)//'" names more than one instance of the '// &
                            'module type of "'//trim(p%FlexInst(k)%Name)//'"', ErrStat, ErrMsg, RoutineName)
            return
         end if
      end do
      if (p%FlexInst(i)%Ins == 0) then
         call SetErrStat(ErrID_Fatal, 'ServoDyn instance "'//trim(p%FlexInst(i)%Name)//'" must name the ElastoDyn instance '// &
                         'it is attached to in its options', ErrStat, ErrMsg, RoutineName)
         return
      end if
      ! No instance is named by two ServoDyn rows
      do j = 1, i - 1
         if (p%FlexInst(j)%ModID /= Module_SrvD) cycle
         if (p%FlexInst(j)%Ins == p%FlexInst(i)%Ins .or. (p%FlexInst(i)%InsSD > 0 .and. p%FlexInst(j)%InsSD == p%FlexInst(i)%InsSD) .or. &
             (p%FlexInst(i)%InsMD > 0 .and. p%FlexInst(j)%InsMD == p%FlexInst(i)%InsMD)) then
            call SetErrStat(ErrID_Fatal, 'ServoDyn instances "'//trim(p%FlexInst(j)%Name)//'" and "'//trim(p%FlexInst(i)%Name)// &
                            '" name the same module instance; an instance can be named by one ServoDyn instance only', &
                            ErrStat, ErrMsg, RoutineName)
            return
         end if
      end do
   end do

   call ReadCom(UnIn, InputFile, 'Section Header: Connections', ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   call ReadVar(UnIn, InputFile, nConn, "NumConnections", "Number of mesh connections (-)", ErrStat2, ErrMsg2, UnEc); if (Failed()) return
   if (nConn < 0) then
      call SetErrStat(ErrID_Fatal, 'NumConnections must not be negative', ErrStat, ErrMsg, RoutineName)
      return
   end if
   allocate (p%FlexConn(nConn), stat=ErrStat2)
   if (ErrStat2 /= 0) then
      call SetErrStat(ErrID_Fatal, 'Error allocating the connection table', ErrStat, ErrMsg, RoutineName)
      return
   end if
   do i = 1, nConn
      call FlexTopo_ReadRow(UnIn, Line, TooLong, ios)
      if (ios /= 0) then
         call SetErrStat(ErrID_Fatal, 'Error reading row '//trim(Num2LStr(i))//' of the connection table', ErrStat, ErrMsg, RoutineName)
         return
      end if
      if (UnEc > 0) write (UnEc, '(A)') trim(Line)
      k = index(Line, '!')
      if (k > 0) Line(k:) = ''
      if (TooLong .or. len_trim(Line) == len(Line)) then
         call SetErrStat(ErrID_Fatal, 'Row '//trim(Num2LStr(i))//' of the connection table is longer than '// &
                         trim(Num2LStr(len(Line) - 1))//' characters', ErrStat, ErrMsg, RoutineName)
         return
      end if
      ! The arrow: "<->" motion and loads, "->" motion only, "<-" loads only
      if (index(Line, '<->') > 0) then
         k = index(Line, '<->'); nArrow = 3
         p%FlexConn(i)%Kind = 'BOTH'
      else if (index(Line, '->') > 0) then
         k = index(Line, '->'); nArrow = 2
         p%FlexConn(i)%Kind = 'MOTION'
      else if (index(Line, '<-') > 0) then
         k = index(Line, '<-'); nArrow = 2
         p%FlexConn(i)%Kind = 'LOAD'
      else
         call SetErrStat(ErrID_Fatal, 'Row '//trim(Num2LStr(i))//' of the connection table has no arrow ("<->", "->" or "<-"): '//trim(Line), &
                         ErrStat, ErrMsg, RoutineName)
         return
      end if
      ! The two ports: each must be a port of a module instance of the module table
      call ParsePortText(adjustl(Line(:k - 1)), trim(adjustl(Line)), p%FlexConn(i)%SrcInst, p%FlexConn(i)%SrcPort, &
                         p%FlexConn(i)%SrcIdx, p%FlexConn(i)%Src)
      if (Failed()) return
      call ParsePortText(adjustl(Line(k + nArrow:)), trim(adjustl(Line)), p%FlexConn(i)%DstInst, p%FlexConn(i)%DstPort, &
                         p%FlexConn(i)%DstIdx, p%FlexConn(i)%Dst)
      if (Failed()) return
   end do

   ! A port on the left of an arrow can be on several rows. A port on the right receives motion from one port only
   ! ("<->" or "->") and returns its loads to one port only ("<->" or "<-"). The ports are compared as resolved
   ! (module instance, port, number), not as written.
   do i = 2, nConn
      do j = 1, i - 1
         if (p%FlexConn(i)%DstInst /= p%FlexConn(j)%DstInst .or. p%FlexConn(i)%DstPort /= p%FlexConn(j)%DstPort .or. &
             p%FlexConn(i)%DstIdx /= p%FlexConn(j)%DstIdx) cycle
         if (p%FlexConn(i)%Kind /= 'LOAD' .and. p%FlexConn(j)%Kind /= 'LOAD') then
            call SetErrStat(ErrID_Fatal, 'Rows '//trim(Num2LStr(j))//' and '//trim(Num2LStr(i))//' of the connection table both send motion to port "'// &
                            trim(p%FlexConn(i)%Dst)//'"; a port can be driven by one port only', ErrStat, ErrMsg, RoutineName)
            return
         end if
         if (p%FlexConn(i)%Kind /= 'MOTION' .and. p%FlexConn(j)%Kind /= 'MOTION') then
            call SetErrStat(ErrID_Fatal, 'Rows '//trim(Num2LStr(j))//' and '//trim(Num2LStr(i))//' of the connection table both take the loads of port "'// &
                            trim(p%FlexConn(i)%Dst)//'"; a port returns its loads to one port only', ErrStat, ErrMsg, RoutineName)
            return
         end if
      end do
   end do

   ! The data of the extra modes are exchanged between an ExtPtfm and a HydroDyn instance that a row connects, so the
   ! pairing must be one-to-one. This is a rule on the table: it does not depend on whether either module has such modes.
   do i = 2, nConn
      if (p%FlexInst(p%FlexConn(i)%SrcInst)%ModID /= Module_ExtPtfm .or. p%FlexInst(p%FlexConn(i)%DstInst)%ModID /= Module_HD) cycle
      do j = 1, i - 1
         if (p%FlexInst(p%FlexConn(j)%SrcInst)%ModID /= Module_ExtPtfm .or. p%FlexInst(p%FlexConn(j)%DstInst)%ModID /= Module_HD) cycle
         if ((p%FlexConn(i)%SrcInst == p%FlexConn(j)%SrcInst) .neqv. (p%FlexConn(i)%DstInst == p%FlexConn(j)%DstInst)) then
            call SetErrStat(ErrID_Fatal, 'Rows '//trim(Num2LStr(j))//' and '//trim(Num2LStr(i))//' of the connection table connect "'// &
                            trim(p%FlexInst(p%FlexConn(j)%SrcInst)%Name)//'" to "'//trim(p%FlexInst(p%FlexConn(j)%DstInst)%Name)//'" and "'// &
                            trim(p%FlexInst(p%FlexConn(i)%SrcInst)%Name)//'" to "'//trim(p%FlexInst(p%FlexConn(i)%DstInst)%Name)// &
                            '"; an ExtPtfm instance is connected to one HydroDyn instance only, and a HydroDyn instance to one '// &
                            'ExtPtfm instance only', ErrStat, ErrMsg, RoutineName)
            return
         end if
      end do
   end do

   call WrScr('')
   call WrScr(' Free-form input file: '//trim(Num2LStr(n))//' module instances and '// &
              trim(Num2LStr(nConn))//' connections.')

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
   !> Resolve a port as written in the connection table, "<instance name>.<port name>" or "<instance name>.<port name>(<number>)":
   !! the instance name must be a name of the module table, the port must be a port of that module type, and a numbered
   !! port must be written with a whole number from 1 and any other port without one. Sets ErrStat2 and ErrMsg2.
   subroutine ParsePortText(Text, RowText, iInst, PortUC, Idx, Canon)
      character(*), intent(in)      :: Text        !< the port as written
      character(*), intent(in)      :: RowText     !< the row, for messages
      integer(IntKi), intent(out)   :: iInst       !< row of the module table
      character(*), intent(out)     :: PortUC      !< port name in upper case
      integer(IntKi), intent(out)   :: Idx         !< port number (0 for a port that is not numbered)
      character(*), intent(out)     :: Canon       !< module abbreviation, instance number, port name and port number
      character(128)                :: PortPart
      integer(IntKi)                :: kDot, kPar, kEnd, ModID
      logical                       :: IsSrc, HasLoad, Found, Numbered
      type(DatLoc)                  :: M1, M2, L1, L2

      ErrStat2 = ErrID_None
      ErrMsg2 = ''
      iInst = 0; Idx = 0; PortUC = ''; Canon = ''

      kDot = index(Text, '.')
      if (kDot <= 1 .or. kDot >= len_trim(Text)) then
         ErrStat2 = ErrID_Fatal
         ErrMsg2 = 'Connection "'//RowText//'": port "'//trim(Text)//'" must be written <instance name>.<port name>'
         return
      end if
      iInst = FlexTopo_FindInst(p, Text(:kDot - 1))
      if (iInst == 0) then
         ErrStat2 = ErrID_Fatal
         ErrMsg2 = 'Connection "'//RowText//'": "'//trim(Text(:kDot - 1))//'" is not the name of a module instance in the module table'
         return
      end if
      ModID = p%FlexInst(iInst)%ModID

      ! Port name and, in parentheses, the port number
      if (len_trim(adjustl(Text(kDot + 1:))) > len(PortPart)) then
         ErrStat2 = ErrID_Fatal
         ErrMsg2 = 'Connection "'//RowText//'": the port name after "'//trim(Text(:kDot))//'" is longer than '// &
                   trim(Num2LStr(len(PortPart)))//' characters'
         return
      end if
      PortPart = adjustl(Text(kDot + 1:))
      kPar = index(PortPart, '(')
      if (kPar > 0) then
         kEnd = index(PortPart, ')')
         ios = 1
         if (kEnd > kPar + 1) then
            if (len_trim(PortPart(kEnd + 1:)) == 0 .and. verify(trim(adjustl(PortPart(kPar + 1:kEnd - 1))), '0123456789') == 0) &
               read (PortPart(kPar + 1:kEnd - 1), *, iostat=ios) Idx
         end if
         if (ios /= 0 .or. Idx < 1) then
            ErrStat2 = ErrID_Fatal
            ErrMsg2 = 'Connection "'//RowText//'": the number of port "'//trim(Text)//'" must be a whole number from 1, written in parentheses'
            return
         end if
         PortPart = PortPart(:kPar - 1)
      end if
      PortUC = PortPart
      call Conv2UC(PortUC)

      call FlexTopo_GetPort(ModID, PortUC, 1, IsSrc, HasLoad, M1, L1, Found)
      if (.not. Found) then
         ErrStat2 = ErrID_Fatal
         if (ModID == Module_SrvD) then
            ErrMsg2 = 'Connection "'//RowText//'": ServoDyn has no ports; it acts on the module instances named in the options of its row'
         else
            ErrMsg2 = 'Connection "'//RowText//'": module '//trim(FlexTopo_Abbr(ModID))//' has no port "'//trim(PortPart)// &
                      '". Its ports, with the side of the arrow each is written on: '//trim(FlexTopo_PortList(ModID))
         end if
         return
      end if

      ! A numbered port resolves to a different mesh for a different number. IceDyn's Leg(N) is the mesh of its N-th instance
      call FlexTopo_GetPort(ModID, PortUC, 2, IsSrc, HasLoad, M2, L2, Found)
      Numbered = M1%i1 /= M2%i1 .or. M1%i2 /= M2%i2 .or. M1%i3 /= M2%i3 .or. M1%i4 /= M2%i4 .or. M1%i5 /= M2%i5
      if (ModID == Module_IceD) Numbered = .true.
      if (Numbered .and. kPar == 0) then
         ErrStat2 = ErrID_Fatal
         ErrMsg2 = 'Connection "'//RowText//'": port "'//trim(Text)//'" is a numbered port and is written '// &
                   'with its number, e.g. "'//trim(Text)//'(1)"'
         return
      else if (kPar > 0 .and. .not. Numbered) then
         ErrStat2 = ErrID_Fatal
         ErrMsg2 = 'Connection "'//RowText//'": port "'//trim(Text)//'" is not a numbered port and is written '// &
                   'without a number'
         return
      end if

      Canon = trim(FlexTopo_Abbr(ModID))//trim(Num2LStr(p%FlexInst(iInst)%Ins))//'.'//trim(PortPart)
      if (Numbered) Canon = trim(Canon)//'('//trim(Num2LStr(Idx))//')'
   end subroutine
end subroutine


!> Abbreviation under which the glue code registers a module type
function FlexTopo_Abbr(ModID) result(Abbr)
   integer(IntKi), intent(in) :: ModID
   character(8)               :: Abbr
   select case (ModID)
   case (Module_ED);       Abbr = 'ED'
   case (Module_BD);       Abbr = 'BD'
   case (Module_AD);       Abbr = 'AD'
   case (Module_IfW);      Abbr = 'IfW'
   case (Module_SrvD);     Abbr = 'SrvD'
   case (Module_SeaSt);    Abbr = 'SEA'
   case (Module_HD);       Abbr = 'HD'
   case (Module_SD);       Abbr = 'SD'
   case (Module_MD);       Abbr = 'MD'
   case (Module_MAP);      Abbr = 'MAP'
   case (Module_FEAM);     Abbr = 'FEAM'
   case (Module_Orca);     Abbr = 'Orca'
   case (Module_IceF);     Abbr = 'IceF'
   case (Module_IceD);     Abbr = 'IceD'
   case (Module_SlD);      Abbr = 'SlD'
   case (Module_ExtPtfm);  Abbr = 'ExtPtfm'
   case (Module_RD);       Abbr = 'RD'
   case (Module_ADsk);     Abbr = 'ADsk'
   case (Module_SED);      Abbr = 'SED'
   case default;           Abbr = '?'
   end select
end function


!> Upper case, without blanks
function FlexTopo_Norm(Str) result(Out)
   character(*), intent(in)   :: Str
   character(128)             :: Out
   integer(IntKi)             :: i, n
   Out = ''
   n = 0
   do i = 1, len_trim(Str)
      if (Str(i:i) == ' ' .or. Str(i:i) == achar(9)) cycle
      n = n + 1
      if (n > len(Out)) exit
      Out(n:n) = Str(i:i)
   end do
   call Conv2UC(Out)
end function


!> Row of the module table with this name (0 if none)
integer(IntKi) function FlexTopo_FindInst(p, Name) result(iInst)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   character(*), intent(in)   :: Name
   integer(IntKi)             :: i
   iInst = 0
   if (.not. allocated(p%FlexInst)) return
   do i = 1, size(p%FlexInst)
      if (FlexTopo_Norm(p%FlexInst(i)%Name) == FlexTopo_Norm(Name)) then
         iInst = i
         return
      end if
   end do
end function


!> Number of instances of a module type
integer(IntKi) function FlexTopo_Count(p, ModID) result(n)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   integer(IntKi), intent(in) :: ModID
   n = 0      ! Standard input format: no module table
   if (allocated(p%FlexInst)) n = count(p%FlexInst(:)%ModID == ModID)
end function


! NOTE: the functions below state what each input format does. They cannot return an error, so for a format that is not
! listed they return "none" (0 or false). Such a format does not get this far: the reader of the primary input file and
! FAST_InitMappings stop with an error.
!> Number of the SubDyn instance that a ServoDyn instance acts on (substructure structural control, cable control); 0 for none.
!! Standard input format: the one SubDyn instance. Free-form input format: the instance named on the ServoDyn row.
integer(IntKi) function FlexTopo_SrvDSubDyn(p, SrvDIns) result(InsSD)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   integer(IntKi), intent(in) :: SrvDIns
   integer(IntKi)             :: i
   InsSD = 0
   select case (p%InputFormat)
   case (InputFormat_Standard)
      InsSD = 1
   case (InputFormat_FreeForm)
      do i = 1, size(p%FlexInst)
         if (p%FlexInst(i)%ModID == Module_SrvD .and. p%FlexInst(i)%Ins == SrvDIns) InsSD = p%FlexInst(i)%InsSD
      end do
   end select
end function


!> True if the substructure structural control of a ServoDyn instance acts on the platform of its ElastoDyn instance.
!! Standard input format: if SubDyn is not used. Free-form input format: if the ServoDyn row names no SubDyn instance.
logical function FlexTopo_SrvDOnPlatform(p, CompSub, SrvDIns) result(OnPtfm)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   integer(IntKi), intent(in) :: CompSub, SrvDIns
   OnPtfm = .false.
   select case (p%InputFormat)
   case (InputFormat_Standard)
      OnPtfm = CompSub /= Module_SD
   case (InputFormat_FreeForm)
      OnPtfm = FlexTopo_SrvDSubDyn(p, SrvDIns) == 0
   end select
end function


!> True if a ServoDyn instance sends its cable commands to MoorDyn. Standard input format: always (the rules use the
!! commands of rotor 1). Free-form input format: if the ServoDyn row names the MoorDyn instance.
logical function FlexTopo_SrvDMoorDyn(p, SrvDIns) result(Acts)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   integer(IntKi), intent(in) :: SrvDIns
   integer(IntKi)             :: i
   Acts = .false.
   select case (p%InputFormat)
   case (InputFormat_Standard)
      Acts = .true.
   case (InputFormat_FreeForm)
      do i = 1, size(p%FlexInst)
         if (p%FlexInst(i)%ModID == Module_SrvD .and. p%FlexInst(i)%Ins == SrvDIns) Acts = p%FlexInst(i)%InsMD > 0
      end do
   end select
end function


!> True if extra-mode data are exchanged between an ExtPtfm and a HydroDyn instance: always in the Standard input format;
!! in the free-form input format only if a connection joins the two. The data follow the mesh connection: the motion of
!! the modes (Loads false) goes with a row that carries motion ("<->" or "->"), the forces on the modes (Loads true) with
!! a row that carries loads ("<->" or "<-"). The reader has checked that the pairing is one-to-one.
logical function FlexTopo_ExtPtfmHD(p, ExtPtfmIns, HDIns, Loads) result(Use)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   integer(IntKi), intent(in) :: ExtPtfmIns, HDIns
   logical, intent(in)        :: Loads           !< true for the forces on the modes, false for the motion of the modes
   integer(IntKi)             :: i
   Use = .false.
   select case (p%InputFormat)
   case (InputFormat_Standard)
      Use = .true.
   case (InputFormat_FreeForm)
      if (.not. allocated(p%FlexConn)) return
      do i = 1, size(p%FlexConn)
         if (p%FlexInst(p%FlexConn(i)%SrcInst)%ModID /= Module_ExtPtfm .or. p%FlexInst(p%FlexConn(i)%SrcInst)%Ins /= ExtPtfmIns) cycle
         if (p%FlexInst(p%FlexConn(i)%DstInst)%ModID /= Module_HD .or. p%FlexInst(p%FlexConn(i)%DstInst)%Ins /= HDIns) cycle
         if (Loads .and. trim(p%FlexConn(i)%Kind) == 'MOTION') cycle
         if ((.not. Loads) .and. trim(p%FlexConn(i)%Kind) == 'LOAD') cycle
         Use = .true.
         return
      end do
   end select
end function


!> True if the cable commands of a ServoDyn instance are used: those of rotor 1 in the Standard input format; in the
!! free-form input format the mapping is only made for the ServoDyn instance that names the module. This is called
!! during the simulation, so the format comes from the glue-code parameters (p_FAST%InputFormat), which a restart restores
logical function FlexTopo_SrvDCableSrc(ModSrc, Fmt) result(Use)
   type(ModDataType), intent(in) :: ModSrc
   integer(IntKi),    intent(in) :: Fmt      !< Format of the primary input file (p_FAST%InputFormat)
   Use = .false.
   select case (Fmt)
   case (InputFormat_Standard)
      Use = ModSrc%iRotor == 1
   case (InputFormat_FreeForm)
      Use = .true.
   end select
end function


!> True if a ServoDyn instance sends its airfoil commands to an AeroDyn rotor. Standard input format: always (the two are
!! only paired if they have the same rotor number). Free-form input format: if the AeroDyn rotor belongs to the rotor of
!! the ServoDyn instance, that is if its hub is connected to the hub of the ElastoDyn (or Simplified-ElastoDyn) instance
!! that the ServoDyn row names; an AeroDyn rotor that belongs to no rotor (rotor number 0) gets no commands. This is called
!! when the mappings are set up
logical function FlexTopo_SrvDAeroDyn(p, ModSrvD, ModAD) result(Acts)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   type(ModDataType), intent(in) :: ModSrvD, ModAD
   Acts = .false.
   select case (p%InputFormat)
   case (InputFormat_Standard)
      Acts = .true.
   case (InputFormat_FreeForm)
      Acts = (ModAD%iRotor /= 0) .and. (ModAD%iRotor == ModSrvD%iRotor)
   end select
end function



!> Text of a connection for messages: left port, arrow, right port
function FlexTopo_ConnText(Conn) result(Text)
   character(*), intent(in)   :: Conn(3)
   character(280)             :: Text
   select case (trim(Conn(3)))
   case ('MOTION'); Text = trim(Conn(1))//' -> '//trim(Conn(2))
   case ('LOAD');   Text = trim(Conn(1))//' <- '//trim(Conn(2))
   case default;    Text = trim(Conn(1))//' <-> '//trim(Conn(2))
   end select
end function



!> Left port of the connection that sends motion to the given port ("<->" or "->")
subroutine FlexTopo_ConnSrc(p, Dst, Src, Found)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   character(*), intent(in)   :: Dst
   character(*), intent(out)  :: Src
   logical, intent(out)       :: Found
   integer(IntKi)             :: i
   Found = .false.
   Src = ''
   if (.not. allocated(p%FlexConn)) return
   do i = 1, size(p%FlexConn)
      if (trim(p%FlexConn(i)%Kind) == 'LOAD') cycle
      if (FlexTopo_Norm(p%FlexConn(i)%Dst) == FlexTopo_Norm(Dst)) then
         Src = p%FlexConn(i)%Src
         Found = .true.
         return
      end if
   end do
end subroutine


!> True if a connection has a source port that starts with SrcPrefix and a destination port that starts with DstPrefix
logical function FlexTopo_HasConn(p, SrcPrefix, DstPrefix) result(Has)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   character(*), intent(in)   :: SrcPrefix, DstPrefix
   integer(IntKi)             :: i
   character(128)             :: S, D, SP, DP
   Has = .false.
   if (.not. allocated(p%FlexConn)) return
   SP = FlexTopo_Norm(SrcPrefix)
   DP = FlexTopo_Norm(DstPrefix)
   do i = 1, size(p%FlexConn)
      if (trim(p%FlexConn(i)%Kind) == 'LOAD') cycle
      S = FlexTopo_Norm(p%FlexConn(i)%Src)
      D = FlexTopo_Norm(p%FlexConn(i)%Dst)
      if (index(S, trim(SP)) == 1 .and. index(D, trim(DP)) == 1) then
         Has = .true.
         return
      end if
   end do
end function


!> Check the connections that name a numbered port of a module instance against the ports that the instance has, and report
!! ports without a connection. The number of ports comes from the module (ElastoDyn: its blades, RigidDyn: PORT POINTS
!! table, MoorDyn: Port<N> attachments, ...), never from the connection table. Called when the module has been initialized
!! and before any mesh of the port is used, so that a port number outside the range never reaches a mesh array.
subroutine FlexTopo_CheckPorts(p, ModID, Ins, PortName, NPort, ModName, CountFrom, UnusedNote, ErrStat, ErrMsg, Skip, Quiet)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   integer(IntKi), intent(in)    :: ModID       !< module type
   integer(IntKi), intent(in)    :: Ins         !< instance number within the module type; 0 for a module type with one row
   character(*), intent(in)      :: PortName    !< name of the numbered port, in upper case, e.g. "PORT"
   integer(IntKi), intent(in)    :: NPort       !< number of ports of that name that the instance has
   character(*), intent(in)      :: ModName     !< the instance, for messages
   character(*), intent(in)      :: CountFrom   !< where the module takes its number of ports from, for the error message
   character(*), intent(in)      :: UnusedNote  !< consequence of a port without a connection, for the warning
   integer(IntKi), intent(out)   :: ErrStat
   character(*), intent(out)     :: ErrMsg
   logical, optional, intent(in) :: Skip(NPort) !< ports that are not reported when they have no connection
   logical, optional, intent(in) :: Quiet       !< true: ports without a connection are not reported

   character(*), parameter    :: RoutineName = 'FlexTopo_CheckPorts'
   integer(IntKi)             :: i, j, iInst, Idx
   character(32)              :: PortConn
   logical                    :: Used(NPort)

   ErrStat = ErrID_None
   ErrMsg = ''
   Used = .false.
   if (allocated(p%FlexConn)) then
      do i = 1, size(p%FlexConn)
         do j = 1, 2
            if (j == 1) then
               iInst = p%FlexConn(i)%SrcInst; PortConn = p%FlexConn(i)%SrcPort; Idx = p%FlexConn(i)%SrcIdx
            else
               iInst = p%FlexConn(i)%DstInst; PortConn = p%FlexConn(i)%DstPort; Idx = p%FlexConn(i)%DstIdx
            end if
            if (p%FlexInst(iInst)%ModID /= ModID) cycle
            if (Ins > 0 .and. p%FlexInst(iInst)%Ins /= Ins) cycle
            if (trim(PortConn) /= trim(PortName)) cycle
            if (Idx < 1 .or. Idx > NPort) then
               call SetErrStat(ErrID_Fatal, 'Connection "'//trim(FlexTopo_ConnText([character(128) :: p%FlexConn(i)%Src, p%FlexConn(i)%Dst, p%FlexConn(i)%Kind]))// &
                               '": '//trim(ModName)//' has '//trim(Num2LStr(NPort))//' port(s) '//trim(CountFrom)//'.', ErrStat, ErrMsg, RoutineName)
               return
            end if
            Used(Idx) = .true.
         end do
      end do
   end if
   if (present(Quiet)) then
      if (Quiet) return
   end if
   do i = 1, NPort
      if (present(Skip)) then
         if (Skip(i)) cycle
      end if
      if (.not. Used(i)) call WrScr(' Warning: '//trim(ModName)//' port '//trim(Num2LStr(i))//' has no connection. '//trim(UnusedNote))
   end do
end subroutine

!> Highest number with which a numbered port of a module instance is written in the connection table (0 if it is not used)
integer(IntKi) function FlexTopo_MaxPortIdx(p, ModID, Ins, PortName) result(MaxIdx)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   integer(IntKi), intent(in)    :: ModID       !< module type
   integer(IntKi), intent(in)    :: Ins         !< instance number within the module type
   character(*), intent(in)      :: PortName    !< name of the numbered port, in upper case
   integer(IntKi)                :: i
   MaxIdx = 0
   if (.not. allocated(p%FlexConn)) return
   do i = 1, size(p%FlexConn)
      if (p%FlexInst(p%FlexConn(i)%SrcInst)%ModID == ModID .and. p%FlexInst(p%FlexConn(i)%SrcInst)%Ins == Ins .and. &
          trim(p%FlexConn(i)%SrcPort) == trim(PortName)) MaxIdx = max(MaxIdx, p%FlexConn(i)%SrcIdx)
      if (p%FlexInst(p%FlexConn(i)%DstInst)%ModID == ModID .and. p%FlexInst(p%FlexConn(i)%DstInst)%Ins == Ins .and. &
          trim(p%FlexConn(i)%DstPort) == trim(PortName)) MaxIdx = max(MaxIdx, p%FlexConn(i)%DstIdx)
   end do
end function


!> Option "at x y z" of a module instance: global reference position
logical function FlexTopo_OptAt(p, iInst, Pos) result(HasAt)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   integer(IntKi), intent(in) :: iInst
   real(ReKi), intent(out)    :: Pos(3)
   integer(IntKi)             :: j, k, ios
   character(64)              :: Key
   HasAt = .false.
   Pos = 0.0_ReKi
   do j = 1, p%FlexInst(iInst)%nOpt - 3
      Key = p%FlexInst(iInst)%Opt(j)
      call Conv2UC(Key)
      if (trim(Key) /= 'AT') cycle
      HasAt = .true.
      do k = 1, 3
         read (p%FlexInst(iInst)%Opt(j + k), *, iostat=ios) Pos(k)
         if (ios /= 0) HasAt = .false.
      end do
      return
   end do
end function


!> Number k of an option word "at(k)"; 0 if the word does not have that form
integer(IntKi) function FlexTopo_AtNumber(Word) result(k)
   character(*), intent(in)   :: Word
   character(64)              :: Key
   integer(IntKi)             :: n, ios
   k = 0
   if (len_trim(Word) > len(Key)) return
   Key = Word
   call Conv2UC(Key)
   n = len_trim(Key)
   if (n < 5) return
   if (Key(1:3) /= 'AT(' .or. Key(n:n) /= ')') return
   if (verify(Key(4:n - 1), '0123456789') /= 0) return
   read (Key(4:n - 1), *, iostat=ios) k
   if (ios /= 0 .or. k < 1) k = 0
end function

!> Option "at(k) x y z" of a SubDyn instance: global reference position of transition piece k
logical function FlexTopo_OptAtNum(p, iInst, Num, Pos) result(HasAt)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   integer(IntKi), intent(in) :: iInst
   integer(IntKi), intent(in) :: Num
   real(ReKi), intent(out)    :: Pos(3)
   integer(IntKi)             :: j, k, ios
   HasAt = .false.
   Pos = 0.0_ReKi
   do j = 1, p%FlexInst(iInst)%nOpt - 3
      if (FlexTopo_AtNumber(p%FlexInst(iInst)%Opt(j)) /= Num) cycle
      HasAt = .true.
      do k = 1, 3
         read (p%FlexInst(iInst)%Opt(j + k), *, iostat=ios) Pos(k)
         if (ios /= 0) HasAt = .false.
      end do
      return
   end do
end function

!> Highest number k among the options "at(k)" of a module instance; 0 without such an option
integer(IntKi) function FlexTopo_MaxAtNum(p, iInst) result(kMax)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   integer(IntKi), intent(in) :: iInst
   integer(IntKi)             :: j
   kMax = 0
   do j = 1, p%FlexInst(iInst)%nOpt
      kMax = max(kMax, FlexTopo_AtNumber(p%FlexInst(iInst)%Opt(j)))
   end do
end function

!> True if a module instance has this option word
logical function FlexTopo_HasOpt(p, iInst, Key) result(Has)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   integer(IntKi), intent(in) :: iInst
   character(*), intent(in)   :: Key
   integer(IntKi)             :: j
   Has = .false.
   do j = 1, p%FlexInst(iInst)%nOpt
      if (FlexTopo_Norm(p%FlexInst(iInst)%Opt(j)) == FlexTopo_Norm(Key)) Has = .true.
   end do
end function


!> Order in which the module instances are initialized (first pass). The order is fixed by module type, so that every
!! module finds the initialization data and the reference placement it takes from others:
!!   1  ElastoDyn, RigidDyn, Simplified-ElastoDyn (own geometry and initial conditions)
!!   2  BeamDyn blades of a rotor (InflowWind takes the rotor radius from them)
!!   3  InflowWind, SeaState, SoilDyn
!!   4  SubDyn, ExtPtfm
!!   5  other BeamDyn instances
!!   6  AeroDyn, AeroDisk
!!   7  HydroDyn, moorings, ice
!!   8  ServoDyn
!! A module can take its reference placement from a module earlier in this list; otherwise the placement is given
!! under Options. The connections play no part here: the initial motion follows them in the second pass
!! (FlexTopo_MotionOrder). All AeroDyn rotors are initialized together, at the first AeroDyn row.
subroutine FlexTopo_InitOrder(p, Order, nOrder, ErrStat, ErrMsg)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   integer(IntKi), intent(out)   :: Order(:)                !< rows of the module table; at least as many as the table has rows
   integer(IntKi), intent(out)   :: nOrder
   integer(IntKi), intent(out)   :: ErrStat
   character(*), intent(out)     :: ErrMsg

   character(*), parameter    :: RoutineName = 'FlexTopo_InitOrder'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: n, i, j, best, Rank, Ins, Idx
   integer(IntKi)             :: Prio(size(Order))
   logical                    :: Placed(size(Order)), Found
   character(128)             :: Abbr, PortName, Src
   character(1024)            :: Msg

   ErrStat = ErrID_None
   ErrMsg = ''
   n = size(p%FlexInst)
   nOrder = 0
   Order = 0

   do i = 1, n
      Placed(i) = .false.
      Rank = FlexTopo_Rank(p%FlexInst(i)%ModID)
      select case (p%FlexInst(i)%ModID)
      case (Module_AD)        ! all AeroDyn rows are initialized at the first AeroDyn row
         do j = 1, i - 1
            if (p%FlexInst(j)%ModID == Module_AD) Placed(i) = .true.
         end do
      case (Module_BD)        ! a blade of a rotor if its root is on an ElastoDyn blade root
         call FlexTopo_ConnSrc(p, 'BD'//trim(Num2LStr(p%FlexInst(i)%Ins))//'.ROOT', Src, Found)
         if (Found) then
            call FlexTopo_ParseSpec(Src, Abbr, Ins, PortName, Idx, ErrStat2, ErrMsg2)
            call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
            if (ErrStat >= AbortErrLev) return
            if (trim(Abbr) == 'ED' .and. trim(PortName) == 'BLADEROOT') Rank = 2
         end if
      end select
      Prio(i) = 1000*Rank + p%FlexInst(i)%Ins
   end do

   do
      best = 0
      do i = 1, n
         if (Placed(i)) cycle
         if (best == 0) then
            best = i
         else if (Prio(i) < Prio(best)) then
            best = i
         end if
      end do
      if (best == 0) exit
      Placed(best) = .true.
      nOrder = nOrder + 1
      Order(nOrder) = best
   end do

   Msg = ''
   do i = 1, nOrder
      Msg = trim(Msg)//' '//trim(p%FlexInst(Order(i))%Name)
   end do
   call WrScr(' Initialization order:'//trim(Msg))
end subroutine


!> Position of a module type in the fixed initialization order (a BeamDyn blade of a rotor has position 2)
integer(IntKi) function FlexTopo_Rank(ModID) result(Rank)
   integer(IntKi), intent(in) :: ModID
   select case (ModID)
   case (Module_SED, Module_RD, Module_ED);              Rank = 1
   case (Module_IfW);                                    Rank = 3
   case (Module_SeaSt);                                  Rank = 4
   case (Module_SlD);                                    Rank = 5
   case (Module_SD);                                     Rank = 6
   case (Module_ExtPtfm);                                Rank = 7
   case (Module_BD);                                     Rank = 8
   case (Module_AD, Module_ADsk);                        Rank = 9
   case (Module_HD);                                     Rank = 10
   case (Module_MAP, Module_MD, Module_FEAM, Module_Orca); Rank = 11
   case (Module_IceF);                                   Rank = 12
   case (Module_IceD);                                   Rank = 13
   case (Module_SrvD);                                   Rank = 14
   case default;                                         Rank = 20
   end select
end function


!> Order in which the initial motion is passed through the model (second pass of the initialization): along the
!! connections, from the modules that no other module drives to those that drive nothing. Only the modules that a
!! connection names are listed. IsSrc marks the modules that supply motion to another module, IsDst those that take
!! motion from another. A closed chain of motion connections has no starting point and is a fatal error.
subroutine FlexTopo_MotionOrder(p, Mods, Order, IsSrc, IsDst, ErrStat, ErrMsg)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   type(ModDataType), intent(in)             :: Mods(:)
   integer(IntKi), allocatable, intent(out)  :: Order(:)
   logical, allocatable, intent(out)         :: IsSrc(:), IsDst(:)
   integer(IntKi), intent(out)               :: ErrStat
   character(*), intent(out)                 :: ErrMsg

   character(*), parameter    :: RoutineName = 'FlexTopo_MotionOrder'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: n, i, j, k, best, nOrder, Ins, Idx, iEnd(2)
   logical, allocatable       :: Before(:, :), Placed(:), OnCycle(:)
   character(128)             :: PortName
   character(1024)            :: Msg

   ErrStat = ErrID_None
   ErrMsg = ''
   n = size(Mods)
   allocate(Order(n), IsSrc(n), IsDst(n), Before(n, n), Placed(n), OnCycle(n))
   IsSrc = .false.
   IsDst = .false.
   Before = .false.
   Order = 0
   nOrder = 0
   if (.not. allocated(p%FlexConn)) then
      Order = Order(1:0)
      return
   end if

   do k = 1, size(p%FlexConn)
      if (trim(p%FlexConn(k)%Kind) == 'LOAD') cycle
      do i = 1, 2
         call FlexTopo_ParsePort(merge(p%FlexConn(k)%Src, p%FlexConn(k)%Dst, i == 1), Mods, iEnd(i), Ins, PortName, Idx, ErrStat2, ErrMsg2)
         call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
         if (ErrStat >= AbortErrLev) return
      end do
      if (iEnd(1) == iEnd(2)) cycle
      IsSrc(iEnd(1)) = .true.
      IsDst(iEnd(2)) = .true.
      Before(iEnd(1), iEnd(2)) = .true.
   end do

   ! Repeatedly take the first module whose sources have all been taken
   Placed = .not. (IsSrc .or. IsDst)
   do
      best = 0
      do i = 1, n
         if (Placed(i)) cycle
         if (any(Before(:, i) .and. .not. Placed)) cycle
         best = i
         exit
      end do
      if (best == 0) exit
      Placed(best) = .true.
      nOrder = nOrder + 1
      Order(nOrder) = best
   end do
   Order = Order(1:nOrder)

   if (.not. all(Placed)) then
      ! Name the modules on a closed chain, not those that only follow one
      OnCycle = .not. Placed
      do
         best = 0
         do i = 1, n
            if (.not. OnCycle(i)) cycle
            if (.not. any(Before(i, :) .and. OnCycle)) then
               OnCycle(i) = .false.
               best = i
            end if
         end do
         if (best == 0) exit
      end do
      Msg = ''
      do i = 1, n
         if (.not. OnCycle(i)) cycle
         PortName = trim(Mods(i)%Abbr)//trim(Num2LStr(Mods(i)%Ins))
         do j = 1, size(p%FlexInst)
            if (p%FlexInst(j)%ModID == Mods(i)%ID .and. p%FlexInst(j)%Ins == Mods(i)%Ins) PortName = p%FlexInst(j)%Name
         end do
         Msg = trim(Msg)//' '//trim(PortName)
      end do
      call SetErrStat(ErrID_Fatal, 'Circular motion connections: each of these module instances takes its motion from '// &
                      'another of them, so the initial motion has no starting point:'//trim(Msg), ErrStat, ErrMsg, RoutineName)
      return
   end if
end subroutine


!> Option "rot roll pitch yaw" of a module instance (degrees): reference orientation, as the direction cosine matrix of
!! a yaw about global z, then a pitch, then a roll. Identity when the option is absent.
logical function FlexTopo_OptRot(p, iInst, DCM) result(HasRot)
   type(FAST_ParameterType), intent(in) :: p     !< glue-code parameters, which hold the module and connection tables
   integer(IntKi), intent(in) :: iInst
   real(R8Ki), intent(out)    :: DCM(3, 3)
   integer(IntKi)             :: j, k, ios
   real(R8Ki)                 :: Ang(3)
   character(64)              :: Key
   HasRot = .false.
   DCM = 0.0_R8Ki
   do k = 1, 3
      DCM(k, k) = 1.0_R8Ki
   end do
   do j = 1, p%FlexInst(iInst)%nOpt - 3
      Key = p%FlexInst(iInst)%Opt(j)
      call Conv2UC(Key)
      if (trim(Key) /= 'ROT') cycle
      HasRot = .true.
      do k = 1, 3
         read (p%FlexInst(iInst)%Opt(j + k), *, iostat=ios) Ang(k)
         if (ios /= 0) HasRot = .false.
      end do
      if (HasRot) DCM = EulerConstructZYX(Ang*D2R_D)
      return
   end do
end function



!> Connection table of the model as text (left port, right port, kind) for FlexTopo_AddMappings, and the module types that
!! the table wires: all but ServoDyn, which stays attached by the rules
subroutine FlexTopo_UseFstTable(p, Mods, Conn, ModIDs)
   type(FAST_ParameterType), intent(in)         :: p           !< glue-code parameters, which hold the module and connection tables
   type(ModDataType), intent(in)                :: Mods(:)
   character(128), allocatable, intent(out)     :: Conn(:,:)
   integer(IntKi), allocatable, intent(out)     :: ModIDs(:)
   integer(IntKi)                               :: i

   if (allocated(p%FlexConn)) then
      allocate (Conn(3, size(p%FlexConn)))
      do i = 1, size(p%FlexConn)
         Conn(1, i) = p%FlexConn(i)%Src
         Conn(2, i) = p%FlexConn(i)%Dst
         Conn(3, i) = p%FlexConn(i)%Kind
      end do
   else
      allocate (Conn(3, 0))
   end if
   allocate (ModIDs(0))
   do i = 1, size(Mods)
      if (Mods(i)%ID == Module_SrvD) cycle
      if (.not. any(ModIDs == Mods(i)%ID)) ModIDs = [ModIDs, Mods(i)%ID]
   end do
end subroutine


!> Split a port specification such as "ED1.BladeRoot(2)" into module abbreviation, instance, port name and port index.
!! A specification without a port, such as "BD4", is accepted and returns a blank port name.
subroutine FlexTopo_ParseSpec(Spec, Abbr, Ins, PortName, Idx, ErrStat, ErrMsg)
   character(*), intent(in)         :: Spec
   character(*), intent(out)        :: Abbr        !< upper case
   integer(IntKi), intent(out)      :: Ins
   character(*), intent(out)        :: PortName    !< upper case
   integer(IntKi), intent(out)      :: Idx
   integer(IntKi), intent(out)      :: ErrStat
   character(*), intent(out)        :: ErrMsg

   character(*), parameter    :: RoutineName = 'FlexTopo_ParseSpec'
   character(128)             :: ModPart, PortPart
   integer(IntKi)             :: k, ios

   ErrStat = ErrID_None
   ErrMsg = ''
   Ins = 1; Idx = 1; PortName = ''; Abbr = ''

   k = index(Spec, '.')
   if (k == 0) then
      ModPart = adjustl(Spec)
      PortPart = ''
   else
      ModPart = adjustl(Spec(:k - 1))
      PortPart = adjustl(Spec(k + 1:))
   end if

   ! Module abbreviation followed by an optional instance number, e.g. BD2 or BD(2)
   k = scan(ModPart, '0123456789(')
   if (k > 0) then
      Abbr = ModPart(:k - 1)
      ModPart = ModPart(k:)
      call StripParens(ModPart)
      read(ModPart, *, iostat=ios) Ins
      if (ios /= 0) then
         call SetErrStat(ErrID_Fatal, 'Invalid module instance in "'//trim(Spec)//'"', ErrStat, ErrMsg, RoutineName)
         return
      end if
   else
      Abbr = ModPart
   end if

   ! Port name followed by an optional index, e.g. BladeRoot(2)
   k = index(PortPart, '(')
   if (k > 0) then
      PortName = PortPart(:k - 1)
      PortPart = PortPart(k:)
      call StripParens(PortPart)
      read(PortPart, *, iostat=ios) Idx
      if (ios /= 0) then
         call SetErrStat(ErrID_Fatal, 'Invalid port index in "'//trim(Spec)//'"', ErrStat, ErrMsg, RoutineName)
         return
      end if
   else
      PortName = PortPart
   end if
   call Conv2UC(PortName)
   call Conv2UC(Abbr)

contains
   subroutine StripParens(Str)
      character(*), intent(inout) :: Str
      integer(IntKi)              :: j
      do j = 1, len(Str)
         if (Str(j:j) == '(' .or. Str(j:j) == ')') Str(j:j) = ' '
      end do
      Str = adjustl(Str)
   end subroutine
end subroutine


!> Find the module instance and port named by a port specification
subroutine FlexTopo_ParsePort(Spec, Mods, iMod, Ins, PortName, Idx, ErrStat, ErrMsg)
   character(*), intent(in)         :: Spec
   type(ModDataType), intent(in)    :: Mods(:)
   integer(IntKi), intent(out)      :: iMod
   integer(IntKi), intent(out)      :: Ins
   character(*), intent(out)        :: PortName
   integer(IntKi), intent(out)      :: Idx
   integer(IntKi), intent(out)      :: ErrStat
   character(*), intent(out)        :: ErrMsg

   character(*), parameter    :: RoutineName = 'FlexTopo_ParsePort'
   character(128)             :: Abbr, ModAbbr
   integer(IntKi)             :: i
   logical                    :: IsLeg

   iMod = 0
   call FlexTopo_ParseSpec(Spec, Abbr, Ins, PortName, Idx, ErrStat, ErrMsg)
   if (ErrStat >= AbortErrLev) return
   if (len_trim(PortName) == 0) then
      call SetErrStat(ErrID_Fatal, 'Port "'//trim(Spec)//'" must be written Module.Port', ErrStat, ErrMsg, RoutineName)
      return
   end if

   ! IceDyn has one row in the module table and runs one instance of the module for each leg of the support structure:
   ! port Leg(N) of that row is the mesh of instance N
   IsLeg = trim(Abbr) == 'ICED' .and. trim(PortName) == 'LEG'
   if (IsLeg) Ins = Idx

   do i = 1, size(Mods)
      ModAbbr = Mods(i)%Abbr
      call Conv2UC(ModAbbr)
      if (trim(ModAbbr) == trim(Abbr) .and. Mods(i)%Ins == Ins) then
         iMod = i
         exit
      end if
   end do
   if (iMod == 0 .and. IsLeg) then
      call SetErrStat(ErrID_Fatal, 'Port "'//trim(Spec)//'": IceDyn has no leg '//trim(Num2LStr(Ins)), ErrStat, ErrMsg, RoutineName)
   else if (iMod == 0) then
      call SetErrStat(ErrID_Fatal, 'Port "'//trim(Spec)//'": this model has no module instance '// &
                      trim(Abbr)//trim(Num2LStr(Ins)), ErrStat, ErrMsg, RoutineName)
   end if
end subroutine


!> Name of a mesh field for the wiring file, e.g. "u%BladeMotion(1)" or "y%Morison%Mesh" (blank if there is none)
function FlexTopo_FieldStr(ModData, DL, IsInput) result(Str)
   type(ModDataType), intent(in) :: ModData
   type(DatLoc), intent(in)      :: DL
   logical, intent(in)           :: IsInput
   character(64)                 :: Str
   character(64)                 :: Name
   character(3)                  :: Tag
   integer(IntKi)                :: k, j

   Str = ''
   if (DL%Num <= 0) return
   if (IsInput) then
      Name = FAST_InputFieldName(ModData, DL)
      Tag = '%u%'
   else
      Name = FAST_OutputFieldName(ModData, DL)
      Tag = '%y%'
   end if
   k = index(Name, Tag)
   if (k == 0) return
   Name = Name(k + 3:)
   if (Name(1:7) == 'rotors(') then       ! AeroDyn: the rotor is given by the module instance
      k = index(Name, ')%')
      if (k == 0) return
      Name = Name(k + 2:)
   end if
   Str = Tag(2:3)
   j = 2
   do k = 1, len_trim(Name)
      if (Name(k:k) /= ' ') then
         j = j + 1
         Str(j:j) = Name(k:k)
      end if
   end do
end function



!> False if a port that carries loads in general has no load mesh in this module instance. The port registry
!! (FlexTopo_GetPort) describes a module type; this function holds what depends on the instance.
!! ElastoDyn: the blade roots take loads only from BeamDyn blades. With the blades modeled by ElastoDyn, the load meshes
!! of the blade roots are not allocated, and BladeRoot(k) supplies motion only (to AeroDyn, for example).
logical function FlexTopo_PortLoadsExist(Turbine, ModData, PortName) result(Exist)
   type(FAST_TurbineType), intent(in) :: Turbine
   type(ModDataType), intent(in)      :: ModData
   character(*), intent(in)           :: PortName      !< upper case
   Exist = .true.
   select case (ModData%ID)
   case (Module_ED)
      if (trim(PortName) == 'BLADEROOT') Exist = Turbine%ED%p(ModData%Ins)%BD4Blades
   end select
end function


!> Meshes behind a port of a module: the port registry (FlexTopo_GetPort)
subroutine FlexTopo_ResolvePort(ModData, PortName, Idx, IsSrc, HasLoad, MotionDL, LoadDL, Found)
   type(ModDataType), intent(in) :: ModData
   character(*), intent(in)      :: PortName      !< upper case
   integer(IntKi), intent(in)    :: Idx
   logical, intent(out)          :: IsSrc
   logical, intent(out)          :: HasLoad
   type(DatLoc), intent(out)     :: MotionDL
   type(DatLoc), intent(out)     :: LoadDL
   logical, intent(out)          :: Found

   call FlexTopo_GetPort(ModData%ID, PortName, Idx, IsSrc, HasLoad, MotionDL, LoadDL, Found)
end subroutine


!> Names of the registered ports of a module, for writing connection tables. The comment above each list gives, for each
!! port, its motion mesh | its load mesh as fields of the module's input (u) and output (y), and the side of the arrow the
!! port is written on. A port followed by (k) is a numbered port. The ports are defined in FlexTopo_GetPort.
subroutine FlexTopo_PortNames(ModID, Names)
   integer(IntKi), intent(in)                :: ModID
   character(16), allocatable, intent(out)   :: Names(:)
   select case (ModID)
   case (Module_ED)
      ! All ports supply motion and receive loads (left of the arrow)
      !    BladeRoot(k):  y%BladeRootMotion(k) | u%BladeRootLoads(k)
      !    Blade(k):      y%BladeLn2Mesh(k)    | u%BladePtLoads(k)
      !    Hub:           y%HubPtMotion        | u%HubPtLoad
      !    Nacelle:       y%NacelleMotion      | u%NacelleLoads
      !    Tower:         y%TowerLn2Mesh       | u%TowerPtLoads
      !    TailFin:       y%TFinCMMotion       | u%TFinCMLoads
      !    Platform:      y%PlatformPtMesh     | u%PlatformPtMesh
      Names = [character(16) :: 'BladeRoot', 'Blade', 'Hub', 'Nacelle', 'Tower', 'TailFin', 'Platform']
   case (Module_BD)
      !    Root:       u%RootMotion  | y%ReactionForce   (right)
      !    Beam:       y%BldMotion   | u%DistrLoad       (left; line loads)
      !    PointLoad:  y%PointMotion | u%PointLoad       (left; point loads, at the finite-element nodes)
      Names = [character(16) :: 'Root', 'Beam', 'PointLoad']
   case (Module_AD)
      ! All ports receive motion and return loads (right of the arrow). The meshes are those of the rotor,
      ! u%rotors(i)%... and y%rotors(i)%...
      !    Blade(k):      u%BladeMotion(k)     | y%BladeLoad(k)
      !    BladeRoot(k):  u%BladeRootMotion(k) | none (motion only)
      !    Hub:           u%HubMotion          | y%HubLoad
      !    Nacelle:       u%NacelleMotion      | y%NacelleLoad
      !    Tower:         u%TowerMotion        | y%TowerLoad
      !    TailFin:       u%TFinMotion         | y%TFinLoad
      !    GS:            u%GSMotion           | y%GSLoad
      Names = [character(16) :: 'Blade', 'BladeRoot', 'Hub', 'Nacelle', 'Tower', 'TailFin', 'GS']
   case (Module_ADsk)
      ! All ports receive motion and return loads (right of the arrow)
      !    Hub:  u%HubMotion | y%AeroLoads
      Names = [character(16) :: 'Hub']
   case (Module_SED)
      ! All ports supply motion and receive loads (left of the arrow)
      !    Hub:           y%HubPtMotion        | u%HubPtLoad
      !    BladeRoot(k):  y%BladeRootMotion(k) | none (motion only)
      !    Nacelle:       y%NacelleMotion      | none (motion only)
      !    Tower:         y%TowerLn2Mesh       | none (motion only)
      Names = [character(16) :: 'Hub', 'BladeRoot', 'Nacelle', 'Tower']
   case (Module_SD)
      !    TP(k):        u%TPMesh(k) | y%Y1Mesh(k)          (right)
      !    StructNodes:  y%Y3Mesh    | u%LMesh              (left)
      !    HydroNodes:   y%Y2Mesh    | u%LMesh              (left)
      !    RBRef:        y%Y0Mesh    | none (motion only)   (left)
      Names = [character(16) :: 'TP', 'StructNodes', 'HydroNodes', 'RBRef']
   case (Module_RD)
      ! All ports supply motion and receive loads (left of the arrow)
      !    Port(k):  y%PortMotion(k) | u%PortLoads(k)
      Names = [character(16) :: 'Port']
   case (Module_HD)
      ! All ports receive motion and return loads (right of the arrow)
      !    Morison:  u%Morison%Mesh | y%Morison%Mesh
      !    WAMIT:    u%WAMITMesh    | y%WAMITMesh
      !    PRP:      u%PRPMesh      | none (motion only)
      Names = [character(16) :: 'Morison', 'WAMIT', 'PRP']
   case (Module_MD)
      ! All ports receive motion and return loads (right of the arrow)
      !    Port(k):  u%CoupledKinematics(k) | y%CoupledLoads(k)
      Names = [character(16) :: 'Port']
   case (Module_MAP, Module_FEAM)
      ! All ports receive motion and return loads (right of the arrow)
      !    Fairleads:  u%PtFairDisplacement     | y%ptFairleadLoad   (MAP)
      !    Fairleads:  u%PtFairleadDisplacement | y%PtFairleadLoad   (FEAMooring)
      Names = [character(16) :: 'Fairleads']
   case (Module_Orca)
      ! All ports receive motion and return loads (right of the arrow)
      !    Platform:  u%PtfmMesh | y%PtfmMesh
      Names = [character(16) :: 'Platform']
   case (Module_IceD)
      ! All ports receive motion and return loads (right of the arrow). Leg(k) is the mesh pair of the k-th IceDyn
      ! instance; there is one instance for each leg
      !    Leg(k):  u%PointMesh | y%PointMesh
      Names = [character(16) :: 'Leg']
   case (Module_IceF)
      ! All ports receive motion and return loads (right of the arrow)
      !    Legs:  u%iceMesh | y%iceMesh
      Names = [character(16) :: 'Legs']
   case (Module_SlD)
      ! All ports receive motion and return loads (right of the arrow)
      !    Soil:  u%SoilMesh | y%SoilMesh
      Names = [character(16) :: 'Soil']
   case (Module_ExtPtfm)
      !    Platform:    u%PtfmMesh | y%PtfmMesh     (right)
      !    HydroBody:   y%FBMesh   | u%FBMesh       (left)
      !    ConnPoints:  y%ConnMesh | u%ConnLDMesh   (left)
      Names = [character(16) :: 'Platform', 'HydroBody', 'ConnPoints']
   case default
      allocate(Names(0))
   end select
end subroutine


!> Text of a port for a connection table: its registered name if it has one, otherwise its mesh fields
!> Ports of a module type with the side of the arrow each one is written on, for messages,
!! e.g. "TP (right), StructNodes (left), HydroNodes (left), RBRef (left)"
function FlexTopo_PortList(ModID) result(Text)
   integer(IntKi), intent(in)    :: ModID
   character(400)                :: Text

   character(16), allocatable    :: Names(:)
   character(16)                 :: NameUC
   integer(IntKi)                :: i
   logical                       :: IsSrc, HasLoad, Found
   type(DatLoc)                  :: MotionDL, LoadDL

   Text = ''
   call FlexTopo_PortNames(ModID, Names)
   if (.not. allocated(Names)) return
   do i = 1, size(Names)
      NameUC = Names(i)
      call Conv2UC(NameUC)
      call FlexTopo_GetPort(ModID, NameUC, 1, IsSrc, HasLoad, MotionDL, LoadDL, Found)
      if (.not. Found) cycle
      if (len_trim(Text) > 0) Text = trim(Text)//','
      Text = trim(Text)//' '//trim(Names(i))//merge(' (left) ', ' (right)', IsSrc)
   end do
   Text = adjustl(Text)
end function


function FlexTopo_PortStr(ModData, MotionDL, LoadDL, IsSrc, HasLoad) result(Str)
   type(ModDataType), intent(in) :: ModData
   type(DatLoc), intent(in)      :: MotionDL, LoadDL
   logical, intent(in)           :: IsSrc, HasLoad      !< HasLoad: the connection transfers loads ("<->" or "<-")
   character(128)                :: Str

   character(16), allocatable    :: Names(:)
   character(16)                 :: NameUC
   integer(IntKi)                :: i
   logical                       :: rIsSrc, rHasLoad, Found, Use
   type(DatLoc)                  :: rM, rL

   Str = trim(ModData%Abbr)//trim(Num2LStr(ModData%Ins))//'.'

   ! IceDyn: one row in the module table, one instance per leg; instance N is port Leg(N) of that row
   if (ModData%ID == Module_IceD) then
      Str = trim(ModData%Abbr)//'1.Leg('//trim(Num2LStr(ModData%Ins))//')'
      return
   end if

   call FlexTopo_PortNames(ModData%ID, Names)
   do i = 1, size(Names)
      NameUC = Names(i)
      call Conv2UC(NameUC)
      call FlexTopo_GetPort(ModData%ID, NameUC, MotionDL%i1, rIsSrc, rHasLoad, rM, rL, Found)
      if (.not. Found) cycle
      if (rIsSrc .neqv. IsSrc) cycle
      if (.not. SameDL(rM, MotionDL)) cycle
      if (HasLoad) then
         Use = rHasLoad
         if (Use) Use = SameDL(rL, LoadDL)
      else
         Use = .true.      ! motion only ("->"): the loads of the port, if it has any, are not transferred
      end if
      if (.not. Use) cycle
      Str = trim(Str)//trim(Names(i))
      if (MotionDL%i1 > 0) Str = trim(Str)//'('//trim(Num2LStr(MotionDL%i1))//')'
      return
   end do

   Str = trim(Str)//'['//trim(FlexTopo_FieldStr(ModData, MotionDL, .not. IsSrc))
   if (HasLoad) Str = trim(Str)//' | '//trim(FlexTopo_FieldStr(ModData, LoadDL, IsSrc))
   Str = trim(Str)//']'

contains
   logical function SameDL(A, B)
      type(DatLoc), intent(in) :: A, B
      SameDL = A%Num == B%Num .and. A%i1 == B%i1 .and. A%i2 == B%i2 .and. A%i3 == B%i3 .and. A%i4 == B%i4 .and. A%i5 == B%i5
   end function
end function


!> Write the mesh wiring of the model as a connection table, in the form of the CONNECTIONS table of the free-form input file.
!! A load mapping and the motion mapping between the same two pairs of meshes make one connection.
!! ServoDyn is left out on purpose: it stays attached by the rules.
subroutine FlexTopo_WriteWiring(FileName, Mappings, Mods, ErrStat, ErrMsg)
   character(*), intent(in)               :: FileName
   type(MappingType), intent(in)          :: Mappings(:)
   type(ModDataType), intent(in)          :: Mods(:)
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'FlexTopo_WriteWiring'
   integer(IntKi)             :: Un, i, j, jM, nPair, nMotion, nLoad, nRule, nSignal
   logical, allocatable       :: Used(:)
   character(128)             :: SrcStr, DstStr

   ErrStat = ErrID_None
   ErrMsg = ''

   call GetNewUnit(Un, ErrStat, ErrMsg)
   call OpenFOutFile(Un, FileName, ErrStat, ErrMsg)
   if (ErrStat >= AbortErrLev) return

   allocate(Used(size(Mappings)))
   Used = .false.
   nPair = 0; nMotion = 0; nLoad = 0; nRule = 0
   nSignal = count(Mappings%MapType == Map_Variable) + count(Mappings%MapType == Map_Custom)

   write(Un, '(A)') '! Mesh connections of this model as a connection table (written by OpenFAST).'
   write(Un, '(A)') '! The CONNECTIONS table of a free-form primary input file takes lines of this form.'
   write(Un, '(A)') '!   left <-> right   motion goes from left to right, loads come back'
   write(Un, '(A)') '!   left ->  right   motion goes from left to right only'
   write(Un, '(A)') '!   left <-  right   loads go from right to left only'
   write(Un, '(A)') '! A port is a name registered for its module. A line marked "no port name" shows meshes for which no port is'
   write(Un, '(A)') '! registered; it cannot be used as a row of a connection table.'
   write(Un, '(A)') ''
   write(Un, '(A)') '! --- Motion and loads'

   ! Load mappings in their order, each with its motion mapping
   do i = 1, size(Mappings)
      if (Mappings(i)%MapType /= Map_LoadMesh) cycle
      if (Mappings(i)%SrcModID == Module_SrvD .or. Mappings(i)%DstModID == Module_SrvD) then
         nRule = nRule + 1
         cycle
      end if
      jM = 0
      do j = 1, size(Mappings)
         if (Mappings(j)%MapType /= Map_MotionMesh .or. Used(j)) cycle
         if (Mappings(j)%iModSrc /= Mappings(i)%iModDst .or. Mappings(j)%iModDst /= Mappings(i)%iModSrc) cycle
         if (.not. MV_EqualDL(Mappings(j)%SrcDL, Mappings(i)%DstDispDL)) cycle
         if (.not. MV_EqualDL(Mappings(j)%DstDL, Mappings(i)%SrcDispDL)) cycle
         jM = j
         exit
      end do
      SrcStr = FlexTopo_PortStr(Mods(Mappings(i)%iModDst), Mappings(i)%DstDispDL, Mappings(i)%DstDL, .true., .true.)
      DstStr = FlexTopo_PortStr(Mods(Mappings(i)%iModSrc), Mappings(i)%SrcDispDL, Mappings(i)%SrcDL, .false., .true.)
      if (jM > 0) then
         Used(jM) = .true.
         nPair = nPair + 1
         call WriteRow(' <-> ')
      else
         nLoad = nLoad + 1
         call WriteRow(' <-  ')
      end if
   end do

   ! Remaining motion mappings
   write(Un, '(A)') ''
   write(Un, '(A)') '! --- Motion only'
   do i = 1, size(Mappings)
      if (Mappings(i)%MapType /= Map_MotionMesh .or. Used(i)) cycle
      if (Mappings(i)%SrcModID == Module_SrvD .or. Mappings(i)%DstModID == Module_SrvD) then
         nRule = nRule + 1
         cycle
      end if
      nMotion = nMotion + 1
      SrcStr = FlexTopo_PortStr(Mods(Mappings(i)%iModSrc), Mappings(i)%SrcDL, DatLoc(0), .true., .false.)
      DstStr = FlexTopo_PortStr(Mods(Mappings(i)%iModDst), Mappings(i)%DstDL, DatLoc(0), .false., .false.)
      call WriteRow(' ->  ')
   end do

   write(Un, '(A)') ''
   write(Un, '(A)') '! '//trim(Num2LStr(nPair))//' connections with motion and loads, '//trim(Num2LStr(nMotion))// &
                    ' with motion only, '//trim(Num2LStr(nLoad))//' with loads only.'
   write(Un, '(A)') '! Not in the table: '//trim(Num2LStr(nRule))//' mesh mappings of ServoDyn and '// &
                    trim(Num2LStr(nSignal))//' variable and custom mappings (signals), which stay rule-based.'

   ! For checking: every mapping of the model in the order in which the glue code applies it
   write(Un, '(A)') ''
   write(Un, '(A)') '! --- All mappings of this model, in order (for comparison between runs)'
   do i = 1, size(Mappings)
      select case (Mappings(i)%MapType)
      case (Map_MotionMesh); SrcStr = 'motion'
      case (Map_LoadMesh);   SrcStr = 'load'
      case (Map_Variable);   SrcStr = 'variable'
      case (Map_Custom);     SrcStr = 'custom'
      case default;          SrcStr = 'other'
      end select
      write(Un, '(A,I4,1X,A8,1X,A)') '!', i, SrcStr(1:8), trim(Mappings(i)%Desc)//'   ['//trim(Mods(Mappings(i)%iModSrc)%Abbr)// &
         trim(Num2LStr(Mods(Mappings(i)%iModSrc)%Ins))//' to '//trim(Mods(Mappings(i)%iModDst)%Abbr)//trim(Num2LStr(Mods(Mappings(i)%iModDst)%Ins))//']'
   end do
   close(Un)

contains
   !> One connection; meshes for which no port is registered are written as a comment, with their fields in brackets
   subroutine WriteRow(Arrow)
      character(*), intent(in) :: Arrow
      if (index(SrcStr, '[') > 0 .or. index(DstStr, '[') > 0) then
         write(Un, '(A)') '! no port name: '//trim(SrcStr)//Arrow//trim(DstStr)
      else
         write(Un, '(A)') SrcStr(1:max(48, len_trim(SrcStr)))//Arrow//trim(DstStr)
      end if
   end subroutine
end subroutine


!> Port registry: the meshes behind each named port of each module.
!! IsSrc = .true.:  the port supplies motion (an output mesh) and receives loads (an input mesh).
!! IsSrc = .false.: the port receives motion (an input mesh) and returns loads (an output mesh).
subroutine FlexTopo_GetPort(ModID, PortName, Idx, IsSrc, HasLoad, MotionDL, LoadDL, Found)
   integer(IntKi), intent(in)    :: ModID
   character(*), intent(in)      :: PortName      !< upper case
   integer(IntKi), intent(in)    :: Idx
   logical, intent(out)          :: IsSrc
   logical, intent(out)          :: HasLoad
   type(DatLoc), intent(out)     :: MotionDL
   type(DatLoc), intent(out)     :: LoadDL
   logical, intent(out)          :: Found

   Found = .true.
   HasLoad = .true.
   IsSrc = .false.
   LoadDL = DatLoc(0)

   select case (ModID)

   case (Module_ED)
      IsSrc = .true.
      select case (trim(PortName))
      case ('BLADEROOT'); MotionDL = DatLoc(ED_y_BladeRootMotion, Idx); LoadDL = DatLoc(ED_u_BladeRootLoads, Idx)
      case ('BLADE');     MotionDL = DatLoc(ED_y_BladeLn2Mesh, Idx);    LoadDL = DatLoc(ED_u_BladePtLoads, Idx)
      case ('HUB');       MotionDL = DatLoc(ED_y_HubPtMotion);          LoadDL = DatLoc(ED_u_HubPtLoad)
      case ('NACELLE');   MotionDL = DatLoc(ED_y_NacelleMotion);        LoadDL = DatLoc(ED_u_NacelleLoads)
      case ('TOWER');     MotionDL = DatLoc(ED_y_TowerLn2Mesh);         LoadDL = DatLoc(ED_u_TowerPtLoads)
      case ('TAILFIN');   MotionDL = DatLoc(ED_y_TFinCMMotion);         LoadDL = DatLoc(ED_u_TFinCMLoads)
      case ('PLATFORM');  MotionDL = DatLoc(ED_y_PlatformPtMesh);       LoadDL = DatLoc(ED_u_PlatformPtMesh)
      case default;       Found = .false.
      end select

   case (Module_BD)
      select case (trim(PortName))
      case ('ROOT');      IsSrc = .false.; MotionDL = DatLoc(BD_u_RootMotion);  LoadDL = DatLoc(BD_y_ReactionForce)
      case ('BEAM');      IsSrc = .true.;  MotionDL = DatLoc(BD_y_BldMotion);   LoadDL = DatLoc(BD_u_DistrLoad)
      case ('POINTLOAD'); IsSrc = .true.;  MotionDL = DatLoc(BD_y_PointMotion); LoadDL = DatLoc(BD_u_PointLoad)
      case default;       Found = .false.
      end select

   case (Module_AD)
      IsSrc = .false.
      select case (trim(PortName))
      case ('BLADE');     MotionDL = DatLoc(AD_u_BladeMotion, Idx);     LoadDL = DatLoc(AD_y_BladeLoad, Idx)
      case ('BLADEROOT'); MotionDL = DatLoc(AD_u_BladeRootMotion, Idx); HasLoad = .false.
      case ('HUB');       MotionDL = DatLoc(AD_u_HubMotion);            LoadDL = DatLoc(AD_y_HubLoad)
      case ('NACELLE');   MotionDL = DatLoc(AD_u_NacelleMotion);        LoadDL = DatLoc(AD_y_NacelleLoad)
      case ('TOWER');     MotionDL = DatLoc(AD_u_TowerMotion);          LoadDL = DatLoc(AD_y_TowerLoad)
      case ('TAILFIN');   MotionDL = DatLoc(AD_u_TFinMotion);           LoadDL = DatLoc(AD_y_TFinLoad)
      case ('GS');        MotionDL = DatLoc(AD_u_GSMotion);             LoadDL = DatLoc(AD_y_GSLoad)        ! general support structure
      case default;       Found = .false.
      end select

   case (Module_ADsk)
      select case (trim(PortName))
      case ('HUB');       MotionDL = DatLoc(ADsk_u_HubMotion);          LoadDL = DatLoc(ADsk_y_AeroLoads)
      case default;       Found = .false.
      end select

   case (Module_SED)
      IsSrc = .true.
      select case (trim(PortName))
      case ('HUB');       MotionDL = DatLoc(SED_y_HubPtMotion);         LoadDL = DatLoc(SED_u_HubPtLoad)
      case ('BLADEROOT'); MotionDL = DatLoc(SED_y_BladeRootMotion, Idx); HasLoad = .false.
      case ('NACELLE');   MotionDL = DatLoc(SED_y_NacelleMotion);       HasLoad = .false.
      case ('TOWER');     MotionDL = DatLoc(SED_y_TowerLn2Mesh);        HasLoad = .false.
      case default;       Found = .false.
      end select

   case (Module_SD)
      select case (trim(PortName))
      case ('TP');          IsSrc = .false.; MotionDL = DatLoc(SD_u_TPMesh, Idx); LoadDL = DatLoc(SD_y_Y1Mesh, Idx)   ! transition piece
      case ('STRUCTNODES'); IsSrc = .true.;  MotionDL = DatLoc(SD_y_Y3Mesh);      LoadDL = DatLoc(SD_u_LMesh)         ! all nodes, full motion
      case ('HYDRONODES');  IsSrc = .true.;  MotionDL = DatLoc(SD_y_Y2Mesh);      LoadDL = DatLoc(SD_u_LMesh)         ! all nodes, motion for hydrodynamics (HydroDyn only)
      case ('RBREF');       IsSrc = .true.;  MotionDL = DatLoc(SD_y_Y0Mesh);      HasLoad = .false.                   ! rigid-body reference point
      case default;         Found = .false.
      end select

   case (Module_RD)
      IsSrc = .true.
      select case (trim(PortName))
      case ('PORT');      MotionDL = DatLoc(RD_y_PortMotion, Idx);      LoadDL = DatLoc(RD_u_PortLoads, Idx)
      case default;       Found = .false.
      end select

   case (Module_HD)
      select case (trim(PortName))
      case ('MORISON');   MotionDL = DatLoc(HydroDyn_u_Morison_Mesh);   LoadDL = DatLoc(HydroDyn_y_Morison_Mesh)
      case ('WAMIT');     MotionDL = DatLoc(HydroDyn_u_WAMITMesh);      LoadDL = DatLoc(HydroDyn_y_WAMITMesh)
      case ('PRP');       MotionDL = DatLoc(HydroDyn_u_PRPMesh);        HasLoad = .false.                    ! platform reference point
      case default;       Found = .false.
      end select

   case (Module_MD)
      select case (trim(PortName))
      case ('PORT');      MotionDL = DatLoc(MD_u_CoupledKinematics, Idx); LoadDL = DatLoc(MD_y_CoupledLoads, Idx)
      case default;       Found = .false.
      end select

   case (Module_MAP)
      select case (trim(PortName))
      case ('FAIRLEADS'); MotionDL = DatLoc(MAP_u_PtFairDisplacement);  LoadDL = DatLoc(MAP_y_ptFairleadLoad)
      case default;       Found = .false.
      end select

   case (Module_FEAM)
      select case (trim(PortName))
      case ('FAIRLEADS'); MotionDL = DatLoc(FEAM_u_PtFairleadDisplacement); LoadDL = DatLoc(FEAM_y_PtFairleadLoad)
      case default;       Found = .false.
      end select

   case (Module_Orca)
      select case (trim(PortName))
      case ('PLATFORM');  MotionDL = DatLoc(Orca_u_PtfmMesh);           LoadDL = DatLoc(Orca_y_PtfmMesh)
      case default;       Found = .false.
      end select

   case (Module_IceD)
      select case (trim(PortName))
      case ('LEG');       MotionDL = DatLoc(IceD_u_PointMesh);          LoadDL = DatLoc(IceD_y_PointMesh)     ! the instance is the leg, see FlexTopo_ParsePort
      case default;       Found = .false.
      end select

   case (Module_IceF)
      select case (trim(PortName))
      case ('LEGS');      MotionDL = DatLoc(IceFloe_u_iceMesh);         LoadDL = DatLoc(IceFloe_y_iceMesh)
      case default;       Found = .false.
      end select

   case (Module_SlD)
      select case (trim(PortName))
      case ('SOIL');      MotionDL = DatLoc(SlD_u_SoilMesh);            LoadDL = DatLoc(SlD_y_SoilMesh)
      case default;       Found = .false.
      end select

   case (Module_ExtPtfm)
      select case (trim(PortName))
      case ('PLATFORM');     IsSrc = .false.; MotionDL = DatLoc(ExtPtfm_u_PtfmMesh); LoadDL = DatLoc(ExtPtfm_y_PtfmMesh)
      case ('HYDROBODY');    IsSrc = .true.;  MotionDL = DatLoc(ExtPtfm_y_FBMesh);   LoadDL = DatLoc(ExtPtfm_u_FBMesh)
      case ('CONNPOINTS');   IsSrc = .true.;  MotionDL = DatLoc(ExtPtfm_y_ConnMesh); LoadDL = DatLoc(ExtPtfm_u_ConnLDMesh)
      case default;          Found = .false.
      end select

   case default
      Found = .false.
   end select
end subroutine


!> Create the mappings of the connection table
subroutine FlexTopo_AddMappings(Mappings, Mods, Turbine, Conn, ErrStat, ErrMsg)
   type(MappingType), allocatable         :: Mappings(:)
   type(ModDataType), intent(inout)       :: Mods(:)
   type(FAST_TurbineType), intent(inout)  :: Turbine
   character(128), intent(in)             :: Conn(:,:)
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'FlexTopo_AddMappings'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: k, i, nBefore, nMap
   integer(IntKi)             :: iMod(2), Ins(2), Idx(2)
   character(128)             :: PortName(2)
   logical                    :: WantMotion, WantLoad
   logical                    :: IsSrc(2), HasLoad(2), Found
   type(DatLoc)               :: MotionDL(2), LoadDL(2)
   character(16)              :: Kind
   character(3)               :: Arrow
   character(280)             :: ConnText
   character(80)              :: Hint
   character(len(Conn))       :: Swapped(3)

   ErrStat = ErrID_None
   ErrMsg = ''

   do k = 1, size(Conn, 2)

      ! Look up both ports
      do i = 1, 2
         call FlexTopo_ParsePort(Conn(i, k), Mods, iMod(i), Ins(i), PortName(i), Idx(i), ErrStat2, ErrMsg2)
         if (Failed()) return
         call FlexTopo_ResolvePort(Mods(iMod(i)), PortName(i), Idx(i), IsSrc(i), HasLoad(i), MotionDL(i), LoadDL(i), Found)
         ! The load side of a port can be absent in this instance; the port is then treated as a motion-only port, so
         ! that its load mesh is never looked up
         if (Found .and. HasLoad(i)) HasLoad(i) = FlexTopo_PortLoadsExist(Turbine, Mods(iMod(i)), PortName(i))
         if (.not. Found) then
            call SetErrStat(ErrID_Fatal, 'Module '//trim(Mods(iMod(i))%Abbr)//' has no port "'//trim(PortName(i))// &
                            '" (connection "'//trim(FlexTopo_ConnText(Conn(:, k)))//'"). Its ports, with the side of the arrow '// &
                            'each is written on: '//trim(FlexTopo_PortList(Mods(iMod(i))%ID)), ErrStat, ErrMsg, RoutineName)
            return
         end if
      end do

      ! Check the direction of the connection: the left port supplies motion, the right port receives it
      if (.not. IsSrc(1) .and. IsSrc(2)) then
         if (trim(Conn(3, k)) == 'BOTH') then
            Swapped = Conn(:, k); Swapped(1) = Conn(2, k); Swapped(2) = Conn(1, k)
            call SetErrStat(ErrID_Fatal, 'Connection "'//trim(FlexTopo_ConnText(Conn(:, k)))//'" is written the wrong way round: the port that '// &
                            'supplies motion is written on the left. Write "'//trim(FlexTopo_ConnText(Swapped))//'"', ErrStat, ErrMsg, RoutineName)
         else
            call SetErrStat(ErrID_Fatal, 'Connection "'//trim(FlexTopo_ConnText(Conn(:, k)))//'" is written the wrong way round: port "'// &
                            trim(Conn(2, k))//'" supplies motion and is written on the left, port "'//trim(Conn(1, k))//'" on the right', &
                            ErrStat, ErrMsg, RoutineName)
         end if
         return
      else if (.not. IsSrc(1)) then
         call SetErrStat(ErrID_Fatal, 'Connection "'//trim(FlexTopo_ConnText(Conn(:, k)))//'": both ports receive motion and return loads. '// &
                         'The port on the left of a connection must be one that supplies motion', ErrStat, ErrMsg, RoutineName)
         return
      else if (IsSrc(2)) then
         call SetErrStat(ErrID_Fatal, 'Connection "'//trim(FlexTopo_ConnText(Conn(:, k)))//'": both ports supply motion and receive loads. '// &
                         'The port on the right of a connection must be one that receives motion', ErrStat, ErrMsg, RoutineName)
         return
      end if
      if (iMod(1) == iMod(2)) then
         call SetErrStat(ErrID_Fatal, 'Connection "'//trim(FlexTopo_ConnText(Conn(:, k)))//'" joins a module to itself', &
                         ErrStat, ErrMsg, RoutineName)
         return
      end if

      nBefore = size(Mappings)
      ! What the arrow asks for: "<->" motion and loads, "->" motion only, "<-" loads only
      WantMotion = trim(Conn(3, k)) /= 'LOAD'
      WantLoad = trim(Conn(3, k)) /= 'MOTION'
      ConnText = FlexTopo_ConnText(Conn(:, k))
      Hint = ''
      if (WantMotion .and. WantLoad) Hint = '; write "->" for a connection that transfers motion only'

      ! Motion mapping from the left port to the right port
      if (WantMotion) then
         call MapMotionMesh(Turbine, Mappings, &
                            SrcMod=Mods(iMod(1)), SrcDL=MotionDL(1), &
                            DstMod=Mods(iMod(2)), DstDL=MotionDL(2), &
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2)
         if (Failed()) return
         if (size(Mappings) == nBefore) then
            call SetErrStat(ErrID_Fatal, 'Connection "'//trim(ConnText)//'": the motion mesh of one of the two ports does not exist in this model', &
                            ErrStat, ErrMsg, RoutineName)
            return
         end if
      end if

      ! Load mapping from the right port to the left port
      if (WantLoad) then
         do i = 1, 2
            if (HasLoad(i)) cycle
            call SetErrStat(ErrID_Fatal, 'Connection "'//trim(ConnText)//'": port "'//trim(Conn(i, k))//'" carries no loads'//trim(Hint), &
                            ErrStat, ErrMsg, RoutineName)
            return
         end do
         ! BeamDyn takes line loads on port "Beam" and point loads on port "PointLoad". Point loads sent to "Beam" would be
         ! turned into line loads by the mesh mapping, which BeamDyn's quadrature does not integrate back to the same load
         if (Mods(iMod(1))%ID == Module_BD .and. trim(PortName(1)) == 'BEAM') then
            if (SrcLoadsArePoints()) then
               call SetErrStat(ErrID_Fatal, 'Connection "'//trim(ConnText)//'": port "'//trim(Conn(2, k))//'" returns point loads, and '// &
                               'port "Beam" of BeamDyn takes line loads only. Use port "PointLoad" of the same BeamDyn instance, '// &
                               'which takes point loads at the finite-element nodes: "'//trim(Mods(iMod(1))%Abbr)// &
                               trim(Num2LStr(Ins(1)))//'.PointLoad"', ErrStat, ErrMsg, RoutineName)
               return
            end if
         end if
         nMap = size(Mappings)
         call MapLoadMesh(Turbine, Mappings, &
                          SrcMod=Mods(iMod(2)), SrcDL=LoadDL(2), SrcDispDL=MotionDL(2), &
                          DstMod=Mods(iMod(1)), DstDL=LoadDL(1), DstDispDL=MotionDL(1), &
                          ErrStat=ErrStat2, ErrMsg=ErrMsg2)
         if (Failed()) return
         if (size(Mappings) == nMap) then
            call SetErrStat(ErrID_Fatal, 'Connection "'//trim(ConnText)//'": the load mesh of one of the two ports does not exist in this model'//trim(Hint), &
                            ErrStat, ErrMsg, RoutineName)
            return
         end if
      end if

      ! Report what was created
      select case (trim(Conn(3, k)))
      case ('MOTION'); Arrow = '-> '; Kind = 'motion only'
      case ('LOAD');   Arrow = '<- '; Kind = 'loads only'
      case default;    Arrow = '<->'; Kind = 'motion + loads'
      end select
      call WrScr('   '//Conn(1, k)(1:46)//' '//Arrow//' '//Conn(2, k)(1:46)//' '//trim(Kind))

      ! Motion only between two ports that both carry loads: warn when those loads exist in this model and no "<-" row
      ! returns them (the warning is written here because the callers do not pass warnings of the mapping set-up on)
      if (.not. WantLoad .and. HasLoad(1) .and. HasLoad(2)) then
         Found = .false.
         do i = 1, size(Conn, 2)
            if (trim(Conn(3, i)) == 'LOAD' .and. Conn(1, i) == Conn(1, k) .and. Conn(2, i) == Conn(2, k)) Found = .true.
         end do
         if (.not. Found) then
            if (LoadMeshesExist()) call WrScr('      Warning: this connection transfers motion only. The loads of "'//trim(Conn(2, k))// &
                                               '" are not returned to "'//trim(Conn(1, k))//'"; write "<->" to return them.')
         end if
      end if

   end do
   call WrScr('')

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
   !> True if the meshes of the load mapping of the present connection (right port to left port) exist in this model
   logical function LoadMeshesExist()
      type(MeshType), pointer :: SrcMesh, SrcDispMesh, DstMesh, DstDispMesh
      integer(IntKi)          :: ErrStat3
      character(ErrMsgLen)    :: ErrMsg3
      LoadMeshesExist = .false.
      call FAST_OutputMeshPointer(Mods(iMod(2)), Turbine, LoadDL(2), SrcMesh, ErrStat3, ErrMsg3); if (ErrStat3 >= AbortErrLev) return
      call FAST_InputMeshPointer(Mods(iMod(2)), Turbine, MotionDL(2), SrcDispMesh, INPUT_CURR, ErrStat3, ErrMsg3); if (ErrStat3 >= AbortErrLev) return
      call FAST_InputMeshPointer(Mods(iMod(1)), Turbine, LoadDL(1), DstMesh, INPUT_CURR, ErrStat3, ErrMsg3); if (ErrStat3 >= AbortErrLev) return
      call FAST_OutputMeshPointer(Mods(iMod(1)), Turbine, MotionDL(1), DstDispMesh, ErrStat3, ErrMsg3)
      if (ErrStat3 >= AbortErrLev) call FAST_InputMeshPointer(Mods(iMod(1)), Turbine, MotionDL(1), DstDispMesh, INPUT_CURR, ErrStat3, ErrMsg3)
      if (ErrStat3 >= AbortErrLev) return
      LoadMeshesExist = SrcMesh%committed .and. DstMesh%committed .and. SrcDispMesh%committed .and. DstDispMesh%committed
   end function
   !> True if the load mesh of the right port of the present connection is made of point elements
   logical function SrcLoadsArePoints()
      type(MeshType), pointer :: SrcMesh
      integer(IntKi)          :: ErrStat3
      character(ErrMsgLen)    :: ErrMsg3
      SrcLoadsArePoints = .false.
      call FAST_OutputMeshPointer(Mods(iMod(2)), Turbine, LoadDL(2), SrcMesh, ErrStat3, ErrMsg3); if (ErrStat3 >= AbortErrLev) return
      if (.not. SrcMesh%committed) return
      SrcLoadsArePoints = SrcMesh%ElemTable(ELEMENT_POINT)%nelem > 0
   end function
end subroutine


subroutine InitMappings_AD(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable         :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_AD'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: i, iBld
   logical                    :: NotCompAeroMaps, CompElastED

   ErrStat = ErrID_None
   ErrMsg = ''

   ! Flag is true if not computing AeroMaps
   NotCompAeroMaps = .not. Turbine%p_FAST%CompAeroMaps

   ! Flag is true if CompElast == Module_ED
   CompElastED = Turbine%p_FAST%CompElast == Module_ED

   ! Select based on source module identifier
   select case (SrcMod%ID)

   case (Module_BD)

      iBld = Turbine%p_FAST%BDBldMap(SrcMod%Ins)
      call MapMotionMesh(Turbine, Mappings, &
                         SrcMod=SrcMod, SrcDL=DatLoc(BD_y_BldMotion), &          ! BD%y(SrcMod%Ins)%BldMotion
                         DstMod=DstMod, DstDL=DatLoc(AD_u_BladeMotion, iBld), &  ! AD%u%rotors(DstMod%Ins)%BladeMotion(iBld)
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                         Active=NotCompAeroMaps)
      if (Failed()) return

   case (Module_ED)

      ! Blade motion
      if (Turbine%p_FAST%CompElast == Module_ED) then
         do i = 1, size(Turbine%ED%y(SrcMod%Ins)%BladeLn2Mesh)
            call MapMotionMesh(Turbine, Mappings, &
                               SrcMod=SrcMod, SrcDL=DatLoc(ED_y_BladeLn2Mesh, i), &  ! ED%y%BladeLn2Mesh(i)
                               DstMod=DstMod, DstDL=DatLoc(AD_u_BladeMotion, i), &   ! AD%u%rotors(DstMod%Ins)%BladeMotion(i)
                               ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                               Active=CompElastED .and. (NotCompAeroMaps .or. (i == 1)))
            if (Failed()) return
         end do
      end if

      ! Blade root motion
      do i = 1, size(Turbine%ED%y(SrcMod%Ins)%BladeRootMotion)
         call MapMotionMesh(Turbine, Mappings, &
                            SrcMod=SrcMod, SrcDL=DatLoc(ED_y_BladeRootMotion, i), &        ! ED%y%BladeRootMotion(i)
                            DstMod=DstMod, DstDL=DatLoc(AD_u_BladeRootMotion, i), &        ! AD%u%rotors(DstMod%Ins)%BladeRootMotion(i)
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                            Active=NotCompAeroMaps)
         if (Failed()) return
      end do

      ! Tower motion
      call MapMotionMesh(Turbine, Mappings, &
                         SrcMod=SrcMod, SrcDL=DatLoc(ED_y_TowerLn2Mesh), &                 ! ED%y%TowerLn2Mesh
                         DstMod=DstMod, DstDL=DatLoc(AD_u_TowerMotion), &                  ! AD%u%rotors(DstMod%Ins)%TowerMotion
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                         Active=NotCompAeroMaps)
      if (Failed()) return

      ! Hub motion
      call MapMotionMesh(Turbine, Mappings, &
                         SrcMod=SrcMod, SrcDL=DatLoc(ED_y_HubPtMotion), &                  ! ED%y%HubPtMotion
                         DstMod=DstMod, DstDL=DatLoc(AD_u_HubMotion), &                    ! AD%u%rotors(DstMod%Ins)%HubMotion
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                         Active=NotCompAeroMaps)
      if (Failed()) return

      ! Nacelle motion
      call MapMotionMesh(Turbine, Mappings, &
                         SrcMod=SrcMod, SrcDL=DatLoc(ED_y_NacelleMotion), &                ! ED%y%NacelleMotion
                         DstMod=DstMod, DstDL=DatLoc(AD_u_NacelleMotion), &                ! AD%u%rotors(DstMod%Ins)%NacelleMotion
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                         Active=NotCompAeroMaps)
      if (Failed()) return

      ! TailFin motion
      call MapMotionMesh(Turbine, Mappings, &
                         SrcMod=SrcMod, SrcDL=DatLoc(ED_y_TFinCMMotion), &                 ! ED%y%TFinCMMotion
                         DstMod=DstMod, DstDL=DatLoc(AD_u_TFinMotion), &                   ! AD%u%rotors(DstMod%Ins)%TFinMotion
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                         Active=NotCompAeroMaps)
      if (Failed()) return

      associate (AD_p_Rotor => Turbine%AD%p%Rotors(DstMod%Ins))
         call MapMotionMesh(Turbine, Mappings, &
                            SrcMod=SrcMod, SrcDL=DatLoc(ED_y_PlatformPtMesh), &            ! ED%y%PlatformPtMesh
                            DstMod=DstMod, DstDL=DatLoc(AD_u_GSMotion), &                  ! AD%u%rotors(DstMod%Ins)%GSMotion
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                            Active=(AD_p_Rotor%hasGSMod.and.(Turbine%p_FAST%CompSub/=Module_SD).and.NotCompAeroMaps))
         if (Failed()) return
      end associate
   
   case (Module_SED)

      ! Loop through blade root motions
      do i = 1, size(Turbine%SED%y%BladeRootMotion)

         ! Blade root motion
         call MapMotionMesh(Turbine, Mappings, &
                            SrcMod=SrcMod, SrcDL=DatLoc(SED_y_BladeRootMotion, i), &      ! SED%y%BladeRootMotion(i)
                            DstMod=DstMod, DstDL=DatLoc(AD_u_BladeRootMotion, i), &       ! AD%u%rotors(DstMod%Ins)%BladeRootMotion(i)
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2)
         if (Failed()) return

         ! Blade motion
         call MapMotionMesh(Turbine, Mappings, &
                            SrcMod=SrcMod, SrcDL=DatLoc(SED_y_BladeRootMotion, i), &      ! SED%y%BladeRootMotion(i)
                            DstMod=DstMod, DstDL=DatLoc(AD_u_BladeMotion, i), &           ! AD%u%rotors(DstMod%Ins)%BladeMotion(i)
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2)
         if (Failed()) return
      end do

      ! Hub motion
      call MapMotionMesh(Turbine, Mappings, &
                         SrcMod=SrcMod, SrcDL=DatLoc(SED_y_HubPtMotion), &       ! SED%y%HubPtMotion
                         DstMod=DstMod, DstDL=DatLoc(AD_u_HubMotion), &          ! AD%u%rotors(DstMod%Ins)%HubMotion
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                         Active=NotCompAeroMaps)
      if (Failed()) return

      ! Tower motion
      call MapMotionMesh(Turbine, Mappings, &
                         SrcMod=SrcMod, SrcDL=DatLoc(SED_y_TowerLn2Mesh), &      ! SED%y%TowerLn2Mesh
                         DstMod=DstMod, DstDL=DatLoc(AD_u_TowerMotion), &        ! AD%u%rotors(DstMod%Ins)%TowerMotion
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

      ! Nacelle motion
      call MapMotionMesh(Turbine, Mappings, &
                         SrcMod=SrcMod, SrcDL=DatLoc(SED_y_NacelleMotion), &     ! SED%y%NacelleMotion
                         DstMod=DstMod, DstDL=DatLoc(AD_u_NacelleMotion), &      ! AD%u%rotors(DstMod%Ins)%NacelleMotion
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

   case (Module_ExtInfw)

      call MapCustom(Mappings, Custom_ExtInfw_to_AD, SrcMod, DstMod, &
                     Active=DstMod%iRotor == 1)

   case (Module_IfW)

      call MapVariable(Mappings, &
                       SrcMod=SrcMod, SrcDL=DatLoc(InflowWind_y_HWindSpeed), &
                       DstMod=DstMod, DstDL=DatLoc(AD_u_HWindSpeed), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                       Active=Turbine%p_FAST%Linearize)
      if (Failed()) return

      call MapVariable(Mappings, &
                       SrcMod=SrcMod, SrcDL=DatLoc(InflowWind_y_PLExp), &
                       DstMod=DstMod, DstDL=DatLoc(AD_u_PLExp), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                       Active=Turbine%p_FAST%Linearize)
      if (Failed()) return

      call MapVariable(Mappings, &
                       SrcMod=SrcMod, SrcDL=DatLoc(InflowWind_y_PropagationDir), &
                       DstMod=DstMod, DstDL=DatLoc(AD_u_PropagationDir), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                       Active=Turbine%p_FAST%Linearize)
      if (Failed()) return

   case (Module_SrvD)

      call MapCustom(Mappings, Custom_SrvD_to_AD, SrcMod, DstMod, Active=FlexTopo_SrvDAeroDyn(Turbine%p_FAST, SrcMod, DstMod))

   case (Module_SD)
      associate (AD_p_Rotor => Turbine%AD%p%Rotors(DstMod%Ins))
         call MapMotionMesh(Turbine, Mappings, &
                            SrcMod=SrcMod, SrcDL=DatLoc(SD_y_Y3Mesh), &    ! SD%y(SrcMod%Ins)%Y3Mesh
                            DstMod=DstMod, DstDL=DatLoc(AD_u_GSMotion), &  ! AD%u%rotors(DstMod%Ins)%GSMotion
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                            Active=(AD_p_Rotor%hasGSMod))
         if (Failed()) return
      end associate
   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_ADsk(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable         :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_ADsk'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2

   ErrStat = ErrID_None
   ErrMsg = ''

   ! Select based on source module identifier
   select case (SrcMod%ID)

   case (Module_ED)

      ! Hub motion
      call MapMotionMesh(Turbine, Mappings, &
                         SrcMod=SrcMod, SrcDL=DatLoc(ED_y_HubPtMotion), &        ! ED%y%HubPtMotion
                         DstMod=DstMod, DstDL=DatLoc(ADsk_u_HubMotion), &        ! ADsk%u%HubMotion
                         Active=SrcMod%Ins == DstMod%Ins, &                      ! Same rotor
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

      call MapCustom(Mappings, Custom_ED_to_ADsk, SrcMod, DstMod)

   case (Module_SED)

      ! Hub motion
      call MapMotionMesh(Turbine, Mappings, &
                         SrcMod=SrcMod, SrcDL=DatLoc(SED_y_HubPtMotion), &       ! ED%y%HubPtMotion
                         DstMod=DstMod, DstDL=DatLoc(ADsk_u_HubMotion), &        ! ADsk%u%HubMotion
                         Active=SrcMod%Ins == DstMod%Ins, &                      ! Same rotor
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

      call MapCustom(Mappings, Custom_SED_to_ADsk, SrcMod, DstMod)

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_BD(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_BD'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: i, iBld
   logical                    :: NotCompAeroMaps, CompAeroAD

   ErrStat = ErrID_None
   ErrMsg = ''

   ! Flag is true if not computing AeroMaps
   NotCompAeroMaps = .not. Turbine%p_FAST%CompAeroMaps

   ! Flag is true of CompAero == Module_AD
   CompAeroAD = Turbine%p_FAST%CompAero == Module_AD

   ! Get the blade number for this BeamDyn instance
   iBld = Turbine%p_FAST%BDBldMap(DstMod%Ins)

   ! Select based on source module identifier
   select case (SrcMod%ID)

   case (Module_AD)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(AD_y_BladeLoad, iBld), &                ! AD%y%rotors(SrcMod%Ins)%BladeLoad(iBld)
                       SrcDispDL=DatLoc(AD_u_BladeMotion, iBld), &          ! AD%u%rotors(SrcMod%Ins)%BladeMotion(iBld)
                       DstDL=DatLoc(BD_u_DistrLoad), &                      ! BD%u(DstMod%Ins)%DistrLoad
                       DstDispDL=DatLoc(BD_y_BldMotion), &                  ! BD%y(DstMod%Ins)%BldMotion
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                       Active=CompAeroAD .and. (NotCompAeroMaps .or. (DstMod%Ins == 1)))
      if (Failed()) return

   case (Module_ED)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_BladeRootMotion, iBld), &             ! ED%y%BladeRootMotion(iBld)
                         DstDL=DatLoc(BD_u_RootMotion), &                        ! BD%u(DstMod%Ins)%RootMotion
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                         Active=NotCompAeroMaps)
      if (Failed()) return

      ! call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
      !                    SrcDL=DatLoc(ED_y_HubPtMotion), &                     ! ED%y%HubED_y_HubPtMotion
      !                    DstDL=DatLoc(BD_u_HubMotion), &                       ! BD%Input(1, DstMod%Ins)%HubMotion
      !                    ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
      !                    Active=NotCompAeroMaps)
      ! if (Failed()) return

   case (Module_ExtLd)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                        SrcDL=DatLoc(ExtLd_y_BladeLoad, iBld), &                 ! ExtLd%y%BladeLoad(iBld), &
                        SrcDispDL=DatLoc(ExtLd_u_BladeMotion, iBld), &           ! ExtLd%u%BladeMotion(iBld)
                        DstDL=DatLoc(BD_u_DistrLoad), &                          ! BD%Input(1, DstMod%Ins)%DistrLoad
                        DstDispDL=DatLoc(BD_y_BldMotion), &                      ! BD%y(DstMod%Ins)%BldMotion
                        ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

   case (Module_SrvD)

      ! Blade structural control; none on an instance that is not a blade of a rotor (blade number 0, which is
      ! possible in the free-form input format only)
      if (iBld > 0) then
         do i = 1, Turbine%SrvD%p(SrcMod%Ins)%NumBStC
            call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                             SrcDL=DatLoc(SrvD_y_BStCLoadMesh, iBld, i), &          ! SrvD%y%BStCLoadMesh(iBld, i), &
                             SrcDispDL=DatLoc(SrvD_u_BStCMotionMesh, iBld, i), &    ! SrvD%u%BStCMotionMesh(iBld, i)
                             DstDL=DatLoc(BD_u_DistrLoad), &                        ! BD%Input(1, DstMod%Ins)%DistrLoad
                             DstDispDL=DatLoc(BD_y_BldMotion), &                    ! BD%y(DstMod%Ins)%BldMotion
                             ErrStat=ErrStat2, ErrMsg=ErrMsg2)
            if (Failed()) return
         end do
      end if

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_ED(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_ED'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: i, j, iBld
   logical                    :: NotCompAeroMaps, CompAeroAD, CompElastED, CompSubSD

   ErrStat = ErrID_None
   ErrMsg = ''

   ! Flag is true if not computing AeroMaps
   NotCompAeroMaps = .not. Turbine%p_FAST%CompAeroMaps

   ! Flag is true of CompAero == Module_AD
   CompAeroAD = Turbine%p_FAST%CompAero == Module_AD

   ! Flag is true if the blades of this ElastoDyn instance are modelled by ElastoDyn (not by BeamDyn)
   CompElastED = .not. Turbine%ED%p(DstMod%Ins)%BD4Blades

   ! Flag is true of CompSub == Module_SD
   CompSubSD = Turbine%p_FAST%CompSub == Module_SD

   ! Select based on source module identifier
   select case (SrcMod%ID)

   case (Module_AD)

      ! Blade Loads
      do i = 1, Turbine%ED%p(DstMod%Ins)%NumBl
         call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                          SrcDL=DatLoc(AD_y_BladeLoad, i), &            ! AD%y%rotors(SrcMod%Ins)%BladeLoad(i)
                          SrcDispDL=DatLoc(AD_u_BladeMotion, i), &      ! AD%u%rotors(SrcMod%Ins)%BladeMotion(i)
                          DstDL=DatLoc(ED_u_BladePtLoads, i), &         ! ED%u%BladePtLoads(i)
                          DstDispDL=DatLoc(ED_y_BladeLn2Mesh, i), &     ! ED%y%BladeLn2Mesh(i)
                          ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                          Active=CompAeroAD .and. CompElastED .and. &
                                 (NotCompAeroMaps .or. (i == 1)))
         if (Failed()) return
      end do

      ! Hub Loads
      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(AD_y_HubLoad), &           ! AD%y%rotors(SrcMod%Ins)%HubLoad
                       SrcDispDL=DatLoc(AD_u_HubMotion), &     ! AD%u%rotors(SrcMod%Ins)%HubMotion
                       DstDL=DatLoc(ED_u_HubPtLoad), &         ! ED%u%HubPtLoad
                       DstDispDL=DatLoc(ED_y_HubPtMotion), &   ! ED%y%HubPtMotion
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                       Active=NotCompAeroMaps)
      if (Failed()) return

      ! Nacelle Loads
      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(AD_y_NacelleLoad), &       ! AD%y%rotors(SrcMod%Ins)%NacelleLoad
                       SrcDispDL=DatLoc(AD_u_NacelleMotion), & ! AD%u%rotors(SrcMod%Ins)%NacelleMotion
                       DstDL=DatLoc(ED_u_NacelleLoads), &      ! ED%u%NacelleLoads
                       DstDispDL=DatLoc(ED_y_NacelleMotion), & ! ED%y%NacelleMotion
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                       Active=NotCompAeroMaps)
      if (Failed()) return

      ! Tail Fin Loads
      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(AD_y_TFinLoad), &          ! AD%y%rotors(SrcMod%Ins)%TFinLoad
                       SrcDispDL=DatLoc(AD_u_TFinMotion), &    ! AD%u%rotors(SrcMod%Ins)%TFinMotion
                       DstDL=DatLoc(ED_u_TFinCMLoads), &       ! ED%u%TFinCMLoads
                       DstDispDL=DatLoc(ED_y_TFinCMMotion), &  ! ED%y%TFinCMMotion
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                       Active=NotCompAeroMaps)
      if (Failed()) return

      ! Tower Loads
      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(AD_y_TowerLoad), &         ! AD%y%rotors(SrcMod%Ins)%TowerLoad
                       SrcDispDL=DatLoc(AD_u_TowerMotion), &   ! AD%u%rotors(SrcMod%Ins)%TowerMotion
                       DstDL=DatLoc(ED_u_TowerPtLoads), &      ! ED%u%TowerPtLoads
                       DstDispDL=DatLoc(ED_y_TowerLn2Mesh), &  ! ED%y%TowerLn2Mesh
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                       Active=CompAeroAD .and. NotCompAeroMaps)
      if (Failed()) return

      ! Generalized support structure
      associate (AD_p_Rotor => Turbine%AD%p%Rotors(SrcMod%Ins))
         call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                            SrcDL=DatLoc(AD_y_GSLoad), &                  ! AD%y%rotors(SrcMod%Ins)%GSLoad
                            SrcDispDL=DatLoc(AD_u_GSMotion),&             ! AD%u%rotors(SrcMod%Ins)%GSMotion
                            DstDL=DatLoc(ED_u_PlatformPtMesh), &          ! ED%u%PlatformPtMesh
                            DstDispDL=DatLoc(ED_y_PlatformPtMesh),&       ! ED%y%PlatformPtMesh
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                            Active=((AD_p_Rotor%GSAero/=GSAero_none).and.(Turbine%p_FAST%CompSub/=Module_SD).and.NotCompAeroMaps))
         if (Failed()) return
      end associate

   case (Module_ADsk)

      ! Hub Loads
      call MapLoadMesh(Turbine, Mappings, &
                       SrcMod=SrcMod, &
                       SrcDL=DatLoc(ADsk_y_AeroLoads), &        ! ADsk%y%AeroLoads
                       SrcDispDL=DatLoc(ADsk_u_HubMotion), &    ! ADsk%u%HubMotion
                       DstMod=DstMod, &
                       DstDL=DatLoc(ED_u_HubPtLoad), &          ! ED%u%HubPtLoad
                       DstDispDL=DatLoc(ED_y_HubPtMotion), &    ! ED%y%HubPtMotion
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

   case (Module_BD)

      ! ! Hub Loads
      ! call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
      !                  SrcDL=DatLoc(BD_y_ReactionForce), &      ! BD%y(SrcMod%Ins)%ReactionForce
      !                  SrcDispDL=DatLoc(BD_u_RootMotion), &     ! BD%u(SrcMod%Ins)%RootMotion
      !                  DstDL=DatLoc(ED_u_HubPtLoad), &          ! ED%u%HubPtLoad
      !                  DstDispDL=DatLoc(ED_y_HubPtMotion), &    ! ED%y%HubPtMotion
      !                  ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
      !                  Active=NotCompAeroMaps)
      ! if (Failed()) return

      ! Get the blade number for this BeamDyn instance
      iBld = Turbine%p_FAST%BDBldMap(SrcMod%Ins)

      ! Blade Root Loads
      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(BD_y_ReactionForce), &                 ! BD%y(SrcMod%Ins)%ReactionForce
                       SrcDispDL=DatLoc(BD_u_RootMotion), &                ! BD%u(SrcMod%Ins)%RootMotion
                       DstDL=DatLoc(ED_u_BladeRootLoads, iBld), &          ! ED%u%BladeRootLoads
                       DstDispDL=DatLoc(ED_y_BladeRootMotion, iBld), &     ! ED%y%BladeRootMotion
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                       Active=NotCompAeroMaps)
      if (Failed()) return

   case (Module_ExtLd)

      ! Blade loads
      do i = 1, Turbine%ED%p(DstMod%Ins)%NumBl
         call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                          SrcDL=DatLoc(ExtLd_y_BladeLoad, i), &            ! ExtLd%y%BladeLoad(i)
                          SrcDispDL=DatLoc(ExtLd_u_BladeMotion, i), &      ! ExtLd%u%BladeMotion(i)
                          DstDL=DatLoc(ED_u_BladePtLoads, i), &            ! ED%u%BladePtLoads(i)
                          DstDispDL=DatLoc(ED_y_BladeLn2Mesh, i), &        ! ED%y%BladeLn2Mesh(i)
                          ErrStat=ErrStat2, ErrMsg=ErrMsg2)
         if (Failed()) return
      end do

      ! Tower load
      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(ExtLd_y_TowerLoad), &                  ! ExtLd%y%TowerLoad
                       SrcDispDL=DatLoc(ExtLd_u_TowerMotion), &            ! ExtLd%u%TowerMotion
                       DstDL=DatLoc(ED_u_TowerPtLoads), &                  ! ED%u%TowerPtLoads
                       DstDispDL=DatLoc(ED_y_TowerLn2Mesh), &              ! ED%y%TowerLn2Mesh
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

   case (Module_ExtPtfm)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(ExtPtfm_y_PtfmMesh), &             ! ExtPtfm%y%PtfmMesh
                       SrcDispDL=DatLoc(ExtPtfm_u_PtfmMesh), &         ! ExtPtfm%u%PtfmMesh
                       DstDL=DatLoc(ED_u_PlatformPtMesh), &            ! ED%u%PlatformPtMesh
                       DstDispDL=DatLoc(ED_y_PlatformPtMesh), &        ! ED%y%PlatformPtMesh
                       Active=Turbine%p_FAST%CompSub == Module_ExtPtfm, &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

   case (Module_FEAM)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(FEAM_y_PtFairleadLoad), &             ! FEAM%y%PtFairleadLoad, &
                       SrcDispDL=DatLoc(FEAM_u_PtFairleadDisplacement), & ! FEAM%u%PtFairleadDisplacement
                       DstDL=DatLoc(ED_u_PlatformPtMesh), &               ! ED%u%PlatformPtMesh
                       DstDispDL=DatLoc(ED_y_PlatformPtMesh), &           ! ED%y%PlatformPtMesh
                       Active=Turbine%p_FAST%CompSub == Module_None, &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

   case (Module_HD)

      ! Platform loads (SubDyn not active)
      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(HydroDyn_y_Morison_Mesh), &        ! HD%y%Morison%Mesh
                       SrcDispDL=DatLoc(HydroDyn_u_Morison_Mesh), &    ! HD%u%Morison%Mesh
                       DstDL=DatLoc(ED_u_PlatformPtMesh), &            ! ED%u%PlatformPtMesh
                       DstDispDL=DatLoc(ED_y_PlatformPtMesh), &        ! ED%y%PlatformPtMesh
                       Active=Turbine%p_FAST%CompSub == Module_None, &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

      ! Platform loads (SubDyn not active)
      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(HydroDyn_y_WAMITMesh), &           ! HD%y%WAMITMesh
                       SrcDispDL=DatLoc(HydroDyn_u_WAMITMesh), &       ! HD%u%WAMITMesh
                       DstDL=DatLoc(ED_u_PlatformPtMesh), &            ! ED%u%PlatformPtMesh
                       DstDispDL=DatLoc(ED_y_PlatformPtMesh), &        ! ED%y%PlatformPtMesh
                       Active=Turbine%p_FAST%CompSub == Module_None, &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

   case (Module_IceD)

      ! Platform loads (SubDyn not active)
      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(IceD_y_PointMesh), &               ! IceD%y%PointMesh
                       SrcDispDL=DatLoc(IceD_u_PointMesh), &           ! IceD%u%PointMesh
                       DstDL=DatLoc(ED_u_PlatformPtMesh), &            ! ED%u%PlatformPtMesh
                       DstDispDL=DatLoc(ED_y_PlatformPtMesh), &        ! ED%y%PlatformPtMesh
                       Active=Turbine%p_FAST%CompSub /= Module_SD, &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

   case (Module_IceF)

      ! Platform loads (SubDyn not active)
      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(IceFloe_y_iceMesh), &              ! IceFloe%y%iceMesh
                       SrcDispDL=DatLoc(IceFloe_u_iceMesh), &          ! IceFloe%u%iceMesh
                       DstDL=DatLoc(ED_u_PlatformPtMesh), &            ! ED%u%PlatformPtMesh
                       DstDispDL=DatLoc(ED_y_PlatformPtMesh), &        ! ED%y%PlatformPtMesh
                       Active=Turbine%p_FAST%CompSub /= Module_SD, &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

   case (Module_MAP)

      ! Platform loads (SubDyn not active)
      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(MAP_y_ptFairleadLoad), &           ! MAP%y%PtFairleadLoad
                       SrcDispDL=DatLoc(MAP_u_PtFairDisplacement), &   ! MAP%u%PtFairDisplacement
                       DstDL=DatLoc(ED_u_PlatformPtMesh), &            ! ED%u%PlatformPtMesh
                       DstDispDL=DatLoc(ED_y_PlatformPtMesh), &        ! ED%y%PlatformPtMesh
                       Active=Turbine%p_FAST%CompSub == Module_None, &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

   case (Module_MD)

      ! Platform loads (SubDyn not active)
      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(MD_y_CoupledLoads, 1), &           ! MD%y%CoupledLoads(1)
                       SrcDispDL=DatLoc(MD_u_CoupledKinematics, 1), &  ! MD%u%CoupledKinematics(1)
                       DstDL=DatLoc(ED_u_PlatformPtMesh), &            ! ED%u%PlatformPtMesh
                       DstDispDL=DatLoc(ED_y_PlatformPtMesh), &        ! ED%y%PlatformPtMesh
                       Active=Turbine%p_FAST%CompSub == Module_None, &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

   case (Module_Orca)

      ! Platform loads (SubDyn not active)
      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(Orca_y_PtfmMesh), &                ! Orca%y%PtfmMesh
                       SrcDispDL=DatLoc(Orca_u_PtfmMesh), &            ! Orca%u%PtfmMesh
                       DstDL=DatLoc(ED_u_PlatformPtMesh), &            ! ED%u%PlatformPtMesh
                       DstDispDL=DatLoc(ED_y_PlatformPtMesh), &        ! ED%y%PlatformPtMesh
                       Active=Turbine%p_FAST%CompSub /= Module_SD, &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

   case (Module_SD)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(SD_y_Y1Mesh,DstMod%Ins), &         ! SD%y%Y1mesh, &
                       SrcDispDL=DatLoc(SD_u_TPMesh,DstMod%Ins), &     ! SD%u%TPMesh
                       DstDL=DatLoc(ED_u_PlatformPtMesh), &            ! ED%u%PlatformPtMesh
                       DstDispDL=DatLoc(ED_y_PlatformPtMesh), &        ! ED%y%PlatformPtMesh
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

   case (Module_SrvD)

      call MapVariable(Mappings, &
                       SrcMod=SrcMod, SrcDL=DatLoc(SrvD_y_BlPitchCom), &
                       DstMod=DstMod, DstDL=DatLoc(ED_u_BlPitchCom), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if (Failed()) return

      call MapVariable(Mappings, &
                       SrcMod=SrcMod, SrcDL=DatLoc(SrvD_y_BlPitchMom), &
                       DstMod=DstMod, DstDL=DatLoc(ED_u_BlPitchMom), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if (Failed()) return

      call MapVariable(Mappings, &
                       SrcMod=SrcMod, SrcDL=DatLoc(SrvD_y_YawMom), &
                       DstMod=DstMod, DstDL=DatLoc(ED_u_YawMom), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if (Failed()) return

      call MapVariable(Mappings, &
                       SrcMod=SrcMod, SrcDL=DatLoc(SrvD_y_GenTrq), &
                       DstMod=DstMod, DstDL=DatLoc(ED_u_GenTrq), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if (Failed()) return

      call MapCustom(Mappings, Custom_SrvD_to_ED, SrcMod, DstMod)

      ! Blade Structural Controller (if ElastoDyn is used for blades)
      do j = 1, Turbine%SrvD%p(SrcMod%Ins)%NumBStC
         do i = 1, Turbine%ED%p(DstMod%Ins)%NumBl
            call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                             SrcDL=DatLoc(SrvD_y_BStCLoadMesh, i, j), &        ! SrvD%y%BStCLoadMesh(i, j), &
                             SrcDispDL=DatLoc(SrvD_u_BStCMotionMesh, i, j), &  ! SrvD%u%BStCMotionMesh(i, j)
                             DstDL=DatLoc(ED_u_BladePtLoads, i), &             ! ED%u%BladePtLoads(i)
                             DstDispDL=DatLoc(ED_y_BladeLn2Mesh, i), &         ! ED%y%BladeLn2Mesh(i)
                             Active=CompElastED, &
                             ErrStat=ErrStat2, ErrMsg=ErrMsg2)                  
            if (Failed()) return
         end do
      end do

      ! Nacelle Structural Controller
      do j = 1, Turbine%SrvD%p(SrcMod%Ins)%NumNStC
         call MapLoadMesh(Turbine, Mappings, &
                          SrcMod=SrcMod, &
                          SrcDL=DatLoc(SrvD_y_NStCLoadMesh, j), &         ! SrvD%y%NStCLoadMesh(j), &
                          SrcDispDL=DatLoc(SrvD_u_NStCMotionMesh, j), &   ! SrvD%u%NStCMotionMesh(j)
                          DstMod=DstMod, &
                          DstDL=DatLoc(ED_u_NacelleLoads), &              ! ED%u%NacelleLoads
                          DstDispDL=DatLoc(ED_y_NacelleMotion), &         ! ED%y%NacelleMotion
                          ErrStat=ErrStat2, ErrMsg=ErrMsg2)
         if (Failed()) return
      end do

      ! Tower Structural Controller
      do j = 1, Turbine%SrvD%p(SrcMod%Ins)%NumTStC
         call MapLoadMesh(Turbine, Mappings, &
                          SrcMod=SrcMod, &
                          SrcDL=DatLoc(SrvD_y_TStCLoadMesh, j), &         ! SrvD%y%TStCLoadMesh(j), &
                          SrcDispDL=DatLoc(SrvD_u_TStCMotionMesh, j), &   ! SrvD%u%TStCMotionMesh(j)
                          DstMod=DstMod, &
                          DstDL=DatLoc(ED_u_TowerPtLoads), &              ! ED%u%TowerLoads
                          DstDispDL=DatLoc(ED_y_TowerLn2Mesh), &          ! ED%y%TowerLn2Mesh
                          ErrStat=ErrStat2, ErrMsg=ErrMsg2)
         if (Failed()) return
      end do

      ! Substructure Structural Controller
      do j = 1, Turbine%SrvD%p(SrcMod%Ins)%NumSStC
         call MapLoadMesh(Turbine, Mappings, &
                          SrcMod=SrcMod, &
                          SrcDL=DatLoc(SrvD_y_SStCLoadMesh, j), &         ! SrvD%y%SStCLoadMesh(j), &
                          SrcDispDL=DatLoc(SrvD_u_SStCMotionMesh, j), &   ! SrvD%u%SStCMotionMesh(j)
                          DstMod=DstMod, &
                          DstDL=DatLoc(ED_u_PlatformPtMesh), &            ! ED%u%PlatformPtMesh
                          DstDispDL=DatLoc(ED_y_PlatformPtMesh), &        ! ED%y%PlatformPtMesh
                          Active=FlexTopo_SrvDOnPlatform(Turbine%p_FAST, Turbine%p_FAST%CompSub, SrcMod%Ins), &
                          ErrStat=ErrStat2, ErrMsg=ErrMsg2)
         if (Failed()) return
      end do

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_RD(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_RD'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2

   ErrStat = ErrID_None
   ErrMsg = ''

   ! A mapping is active only if RigidDyn has the port of that module (port RD_Port_HD for HydroDyn, RD_Port_MD for MoorDyn)

   select case (SrcMod%ID)

   case (Module_HD)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(HydroDyn_y_Morison_Mesh), &        ! HD%y%Morison%Mesh
                       SrcDispDL=DatLoc(HydroDyn_u_Morison_Mesh), &    ! HD%u%Morison%Mesh
                       DstDL=DatLoc(RD_u_PortLoads, RD_Port_HD), &     ! RD%u%PortLoads(RD_Port_HD)
                       DstDispDL=DatLoc(RD_y_PortMotion, RD_Port_HD), & ! RD%y%PortMotion(RD_Port_HD)
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                       Active=Turbine%RD%p%NPort >= RD_Port_HD); if (Failed()) return

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(HydroDyn_y_WAMITMesh), &           ! HD%y%WAMITMesh
                       SrcDispDL=DatLoc(HydroDyn_u_WAMITMesh), &       ! HD%u%WAMITMesh
                       DstDL=DatLoc(RD_u_PortLoads, RD_Port_HD), &     ! RD%u%PortLoads(RD_Port_HD)
                       DstDispDL=DatLoc(RD_y_PortMotion, RD_Port_HD), & ! RD%y%PortMotion(RD_Port_HD)
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                       Active=Turbine%RD%p%NPort >= RD_Port_HD); if (Failed()) return

   case (Module_MD)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(MD_y_CoupledLoads, 1), &           ! MD%y%CoupledLoads(1)
                       SrcDispDL=DatLoc(MD_u_CoupledKinematics, 1), &  ! MD%u%CoupledKinematics(1)
                       DstDL=DatLoc(RD_u_PortLoads, RD_Port_MD), &     ! RD%u%PortLoads(RD_Port_MD)
                       DstDispDL=DatLoc(RD_y_PortMotion, RD_Port_MD), & ! RD%y%PortMotion(RD_Port_MD)
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                       Active=Turbine%RD%p%NPort >= RD_Port_MD); if (Failed()) return

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_SED(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_SED'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: i, j

   ErrStat = ErrID_None
   ErrMsg = ''

   ! Select based on source module identifier
   select case (SrcMod%ID)

   case (Module_AD)

      ! Blade Loads
      do i = 1, size(Turbine%AD%y%rotors(SrcMod%Ins)%BladeLoad)
         call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                          SrcDL=DatLoc(AD_y_BladeLoad, i), &            ! AD%y%rotors(SrcMod%Ins)%BladeLoad(i)
                          SrcDispDL=DatLoc(AD_u_BladeMotion, i), &      ! AD%u%rotors(SrcMod%Ins)%BladeMotion(i)
                          DstDL=DatLoc(SED_u_HubPtLoad), &              ! SED%u%HubPtLoad
                          DstDispDL=DatLoc(SED_y_HubPtMotion), &        ! SED%y%HubPtMotion
                          ErrStat=ErrStat2, ErrMsg=ErrMsg2)
         if (Failed()) return
      end do

   case (Module_ADsk)

      ! Hub Loads
      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(ADsk_y_AeroLoads), &                ! ADsk%y%AeroLoads
                       SrcDispDL=DatLoc(ADsk_u_HubMotion), &            ! ADsk%u%HubMotion
                       DstDL=DatLoc(SED_u_HubPtLoad), &                 ! SED%u%HubPtLoad
                       DstDispDL=DatLoc(SED_y_HubPtMotion), &           ! SED%y%HubPtMotion
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

   case (Module_SrvD)

      call MapCustom(Mappings, Custom_SrvD_to_SED, SrcMod, DstMod)

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_ExtInfw(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_ExtInfw'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: i

   ErrStat = ErrID_None
   ErrMsg = ''

   select case (SrcMod%ID)

   case (Module_AD)
      call MapCustom(Mappings, Custom_AD_to_ExtInfw, SrcMod, DstMod)

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_ExtLd(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_ExtLd'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: i, k, iBld
   logical                    :: CompElastED

   ErrStat = ErrID_None
   ErrMsg = ''

   ! Flag is true if CompElast == Module_ED
   CompElastED = Turbine%p_FAST%CompElast == Module_ED

   select case (SrcMod%ID)
   case (Module_AD)

      ! Blade Loads
      do i = 1, size(Turbine%AD%y%rotors(SrcMod%Ins)%BladeLoad)
         call MapLoadMesh(Turbine, Mappings, &
                          SrcMod=SrcMod, &
                          SrcDL=DatLoc(AD_y_BladeLoad, i), &            ! AD%y%rotors(SrcMod%Ins)%BladeLoad(i)
                          SrcDispDL=DatLoc(AD_u_BladeMotion, i), &      ! AD%u%rotors(SrcMod%Ins)%BladeMotion(i)
                          DstMod=DstMod, &
                          DstDL=DatLoc(ExtLd_u_BladeLoadAD, i), &       ! ExtLd%u%BladeLoadAD(i)
                          DstDispDL=DatLoc(ExtLd_u_BladeMotion, i), &   ! ExtLd%u%BladeMotion(i)
                          ErrStat=ErrStat2, ErrMsg=ErrMsg2)
         if (Failed()) return
      end do

      ! Tower Loads
      call MapLoadMesh(Turbine, Mappings, &
                       SrcMod=SrcMod, &
                       SrcDL=DatLoc(AD_y_TowerLoad), &               ! AD%y%rotors(SrcMod%Ins)%TowerLoad
                       SrcDispDL=DatLoc(AD_u_TowerMotion), &         ! AD%u%rotors(SrcMod%Ins)%TowerMotion
                       DstMod=DstMod, &
                       DstDL=DatLoc(ExtLd_u_TowerLoadAD), &          ! ExtLd%u%TowerLoadAD
                       DstDispDL=DatLoc(ExtLd_u_TowerMotion), &      ! ExtLd%u%TowerMotion
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return
      

   case (Module_BD)

      ! Blade motion
      iBld = Turbine%p_FAST%BDBldMap(SrcMod%Ins)
      call MapMotionMesh(Turbine, Mappings, &
                         SrcMod=SrcMod, SrcDL=DatLoc(BD_y_BldMotion), &             ! BD%y(SrcMod%Ins)%BldMotion
                         DstMod=DstMod, DstDL=DatLoc(ExtLd_u_BladeMotion, iBld), &  ! ExtLd%u%BladeMotion(iBld)
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if(Failed()) return

   case (Module_ED)

      call MapCustom(Mappings, Custom_ED_to_ExtLd, SrcMod, DstMod)

      ! Blade motion
      do i = 1, Turbine%ED%p(SrcMod%Ins)%NumBl
         call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                            SrcDL=DatLoc(ED_y_BladeLn2Mesh, i), &        ! ED%y%BladeLn2Mesh(i)
                            DstDL=DatLoc(ExtLd_u_BladeMotion, i), &      ! ExtLd%u%BladeMotion(i)
                            Active=CompElastED, &
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2)
         if(Failed()) return
      end do

      ! Blade root motion
      do i = 1, Turbine%ED%p(SrcMod%Ins)%NumBl
         call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                            SrcDL=DatLoc(ED_y_BladeRootMotion, i), &     ! ED%y%BladeRootMotion(i)
                            DstDL=DatLoc(ExtLd_u_BladeRootMotion, i), &  ! ExtLd%u%BladeRootMotion(i)
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2)
         if(Failed()) return
      end do

      ! Tower motion
      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_TowerLn2Mesh), &              ! ED%y%TowerLn2Mesh
                         DstDL=DatLoc(ExtLd_u_TowerMotion), &            ! ExtLd%u%TowerMotion
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if(Failed()) return

      ! Hub motion
      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_HubPtMotion), &               ! ED%y%HubPtMotion
                         DstDL=DatLoc(ExtLd_u_HubMotion), &              ! ExtLd%u%HubMotion
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if(Failed()) return

      ! Nacelle motion
      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_NacelleMotion), &             ! ED%y%NacelleMotion
                         DstDL=DatLoc(ExtLd_u_NacelleMotion), &          ! ExtLd%u%NacelleMotion
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if(Failed()) return

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_ExtPtfm(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_ExtPtfm'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: i

   ErrStat = ErrID_None
   ErrMsg = ''

   select case (SrcMod%ID)

   case (Module_ED)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_PlatformPtMesh), &                    ! ED%y%PlatformPtMesh
                         DstDL=DatLoc(ExtPtfm_u_PtfmMesh), &                     ! ExtPtfm%u%PtfmMesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_HD)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(HydroDyn_y_Morison_Mesh), &
                       SrcDispDL=DatLoc(HydroDyn_u_Morison_Mesh), &
                       DstDL=DatLoc(ExtPtfm_u_FBMesh), &
                       DstDispDL=DatLoc(ExtPtfm_y_FBMesh), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2);  if (Failed()) return

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(HydroDyn_y_WAMITMesh), &
                       SrcDispDL=DatLoc(HydroDyn_u_WAMITMesh), &
                       DstDL=DatLoc(ExtPtfm_u_FBMesh), &
                       DstDispDL=DatLoc(ExtPtfm_y_FBMesh), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2);  if (Failed()) return

      ! Forces on the modes of ExtPtfm from the HydroDyn instance it is connected to
      if ( Turbine%ExtPtfm%p(DstMod%Ins)%nCB>0_IntKi .and. FlexTopo_ExtPtfmHD(Turbine%p_FAST, DstMod%Ins, SrcMod%Ins, Loads=.true.)) then
         call MapVariable(Mappings, &
                          SrcMod=SrcMod, SrcDL=DatLoc(HydroDyn_y_FAddDOF), &
                          DstMod=DstMod, DstDL=DatLoc(ExtPtfm_u_Fm), &
                          ErrStat=ErrStat2, ErrMsg=ErrMsg2); if (Failed()) return
      end if

   case (Module_MD)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(MD_y_CoupledLoads, 1), &             ! MD%y%CoupledLoads(1)
                       SrcDispDL=DatLoc(MD_u_CoupledKinematics, 1), &    ! MD%u%CoupledKinematics(1)
                       DstDL=DatLoc(ExtPtfm_u_ConnLDMesh), &             ! ExtPtfm%u%ConnLDMesh
                       DstDispDL=DatLoc(ExtPtfm_y_ConnMesh), &           ! ExtPtfm%y%ConnMesh
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_MAP)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(MAP_y_ptFairleadLoad), &             ! MAP%y%PtFairleadLoad
                       SrcDispDL=DatLoc(MAP_u_PtFairDisplacement), &     ! MAP%u%PtFairDisplacement
                       DstDL=DatLoc(ExtPtfm_u_ConnLDMesh), &             ! ExtPtfm%u%ConnLDMesh
                       DstDispDL=DatLoc(ExtPtfm_y_ConnMesh), &           ! ExtPtfm%y%ConnMesh
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_FEAM)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(FEAM_y_PtFairleadLoad), &             ! FEAM%y%PtFairleadLoad, &
                       SrcDispDL=DatLoc(FEAM_u_PtFairleadDisplacement), & ! FEAM%u%PtFairleadDisplacement
                       DstDL=DatLoc(ExtPtfm_u_ConnLDMesh), &             ! ExtPtfm%u%ConnLDMesh
                       DstDispDL=DatLoc(ExtPtfm_y_ConnMesh), &           ! ExtPtfm%y%ConnMesh
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_FEAM(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_FEAM'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: i

   ErrStat = ErrID_None
   ErrMsg = ''

   select case (SrcMod%ID)

   case (Module_ED)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_PlatformPtMesh), &             ! ED%y%PlatformPtMesh
                         DstDL=DatLoc(FEAM_u_PtFairleadDisplacement), &   ! FEAM%u%PtFairleadDisplacement
                         Active=Turbine%p_FAST%CompSub == Module_None, &
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_SD)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(SD_y_Y3Mesh), &                     ! SD%y%y3Mesh
                         DstDL=DatLoc(FEAM_u_PtFairleadDisplacement), &   ! FEAM%u%PtFairleadDisplacement
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_ExtPtfm)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ExtPtfm_y_ConnMesh), &              ! ExtPtfm_y_ConnMesh
                         DstDL=DatLoc(FEAM_u_PtFairleadDisplacement), &   ! MD%u%CoupledKinematics(1)
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_HD(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_HD'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: i

   ErrStat = ErrID_None
   ErrMsg = ''

   select case (SrcMod%ID)

   case (Module_ED)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_PlatformPtMesh), &          ! ED%y%PlatformPtMesh
                         DstDL=DatLoc(HydroDyn_u_PRPMesh), &           ! HD%u%PRPMesh
                         Active=Turbine%p_FAST%CompSub == Module_None, &
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_PlatformPtMesh), &       ! ED%y%PlatformPtMesh
                         DstDL=DatLoc(HydroDyn_u_Morison_Mesh), &   ! HD%u%Morison%Mesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                         Active=Turbine%p_FAST%CompSub == Module_None); if(Failed()) return

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_PlatformPtMesh), &       ! ED%y%PlatformPtMesh
                         DstDL=DatLoc(HydroDyn_u_WAMITMesh), &      ! HD%u%WAMITMesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                         Active=Turbine%p_FAST%CompSub == Module_None); if(Failed()) return

   case (Module_RD)

      ! The HydroDyn port drives every HydroDyn mesh. The platform reference point (PRP) is at the origin, so it follows
      ! the body that owns the port point nearest the origin
      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(RD_y_PortMotion, RD_Port_HD), &  ! RD%y%PortMotion(RD_Port_HD)
                         DstDL=DatLoc(HydroDyn_u_PRPMesh), &           ! HD%u%PRPMesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                         Active=Turbine%RD%p%NPort >= RD_Port_HD); if(Failed()) return

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(RD_y_PortMotion, RD_Port_HD), &  ! RD%y%PortMotion(RD_Port_HD)
                         DstDL=DatLoc(HydroDyn_u_Morison_Mesh), &      ! HD%u%Morison%Mesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                         Active=Turbine%RD%p%NPort >= RD_Port_HD); if(Failed()) return

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(RD_y_PortMotion, RD_Port_HD), &  ! RD%y%PortMotion(RD_Port_HD)
                         DstDL=DatLoc(HydroDyn_u_WAMITMesh), &         ! HD%u%WAMITMesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                         Active=Turbine%RD%p%NPort >= RD_Port_HD); if(Failed()) return

   case (Module_SeaSt)

      call MapVariable(Mappings, &
                       SrcMod=SrcMod, SrcDL=DatLoc(SeaSt_y_WaveElev0), &
                       DstMod=DstMod, DstDL=DatLoc(HydroDyn_u_WaveElev0), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                       Active=Turbine%p_FAST%Linearize); if (Failed()) return

   case (Module_SD)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(SD_y_Y0Mesh), &                  ! SD%y%Y0Mesh
                         DstDL=DatLoc(HydroDyn_u_PRPMesh), &           ! HD%u%PRPMesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(SD_y_Y2Mesh), &                  ! SD%y%Y2Mesh
                         DstDL=DatLoc(HydroDyn_u_Morison_Mesh), &      ! HD%u%Morison%Mesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(SD_y_Y2Mesh), &                  ! SD%y%Y2Mesh
                         DstDL=DatLoc(HydroDyn_u_WAMITMesh), &         ! HD%u%WAMITMesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_ExtPtfm)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ExtPtfm_y_FBMesh), &             ! ExtPtfm%y%FBMesh
                         DstDL=DatLoc(HydroDyn_u_PRPMesh), &           ! HD%u%PRPMesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ExtPtfm_y_FBMesh), &             ! ExtPtfm%y%FBMesh
                         DstDL=DatLoc(HydroDyn_u_Morison_Mesh), &      ! HD%u%Morison%Mesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ExtPtfm_y_FBMesh), &             ! ExtPtfm%y%FBMesh
                         DstDL=DatLoc(HydroDyn_u_WAMITMesh), &         ! HD%u%WAMITMesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

      ! Motion of the additional degrees of freedom of HydroDyn from the ExtPtfm instance it is connected to
      if ( Turbine%HD%p(DstMod%Ins)%HasAddDOF .and. FlexTopo_ExtPtfmHD(Turbine%p_FAST, SrcMod%Ins, DstMod%Ins, Loads=.false.)) then
         call MapVariable(Mappings, &
                          SrcMod=SrcMod, SrcDL=DatLoc(ExtPtfm_y_qm), &
                          DstMod=DstMod, DstDL=DatLoc(HydroDyn_u_qAddDOF), &
                          ErrStat=ErrStat2, ErrMsg=ErrMsg2); if (Failed()) return

         call MapVariable(Mappings, &
                          SrcMod=SrcMod, SrcDL=DatLoc(ExtPtfm_y_qmdot), &
                          DstMod=DstMod, DstDL=DatLoc(HydroDyn_u_qAddDOFDot), &
                          ErrStat=ErrStat2, ErrMsg=ErrMsg2); if (Failed()) return

         call MapVariable(Mappings, &
                          SrcMod=SrcMod, SrcDL=DatLoc(ExtPtfm_y_qmdotdot), &
                          DstMod=DstMod, DstDL=DatLoc(HydroDyn_u_qAddDOFDotDot), &
                          ErrStat=ErrStat2, ErrMsg=ErrMsg2); if (Failed()) return
      end if
   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_IceD(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_IceD'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2

   ErrStat = ErrID_None
   ErrMsg = ''

   select case (SrcMod%ID)
   case (Module_ED)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_PlatformPtMesh), &          ! ED%y%PlatformPtMesh
                         DstDL=DatLoc(IceD_u_PointMesh), &             ! IceD%u%PointMesh
                         Active=Turbine%p_FAST%CompSub /= Module_SD, &
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_SD)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(SD_y_Y3Mesh), &                  ! SD%y%y3Mesh
                         DstDL=DatLoc(IceD_u_PointMesh), &             ! IceD%u%PointMesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_IceF(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_IceF'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2

   ErrStat = ErrID_None
   ErrMsg = ''

   select case (SrcMod%ID)
   case (Module_ED)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_PlatformPtMesh), &          ! ED%y%PlatformPtMesh
                         DstDL=DatLoc(IceFloe_u_iceMesh), &            ! IceFloe%u%iceMesh
                         Active=Turbine%p_FAST%CompSub /= Module_SD, &
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_SD)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(SD_y_Y3Mesh), &                  ! SD%y%y3Mesh
                         DstDL=DatLoc(IceFloe_u_iceMesh), &            ! IceFloe%u%iceMesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_IfW(Mappings, SrcMod, DstMod, T, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: T           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_IfW'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2

   ErrStat = ErrID_None
   ErrMsg = ''

   select case (SrcMod%ID)
   case (Module_SED)
      call MapCustom(Mappings, Custom_SED_to_IfW, SrcMod, DstMod)
   case (Module_ED)
      call MapCustom(Mappings, Custom_ED_to_IfW, SrcMod, DstMod)
   case (Module_SrvD)
      call MapCustom(Mappings, Custom_SrvD_to_IfW, SrcMod, DstMod)
   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_MAP(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_MAP'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2

   ErrStat = ErrID_None
   ErrMsg = ''

   select case (SrcMod%ID)
   case (Module_ED)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_PlatformPtMesh), &       ! ED%y%PlatformPtMesh
                         DstDL=DatLoc(MAP_u_PtFairDisplacement), &  ! MAPp%u%PtFairDisplacement
                         Active=Turbine%p_FAST%CompSub == Module_None, &
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_SD)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(SD_y_Y3Mesh), &                  ! SD%y%y3Mesh
                         DstDL=DatLoc(MAP_u_PtFairDisplacement), &     ! MAPp%u%PtFairDisplacement
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_ExtPtfm)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ExtPtfm_y_ConnMesh), &          ! ExtPtfm_y_ConnMesh
                         DstDL=DatLoc(MAP_u_PtFairDisplacement), &    ! MD%u%CoupledKinematics(1)
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_MD(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable         :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_MD'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2

   ErrStat = ErrID_None
   ErrMsg = ''

   select case (SrcMod%ID)

   case (Module_ED)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_PlatformPtMesh), &          ! ED%y%PlatformPtMesh
                         DstDL=DatLoc(MD_u_CoupledKinematics, 1), &    ! MD%u%CoupledKinematics(1)
                         Active=Turbine%p_FAST%CompSub == Module_None, &
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_SD)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(SD_y_Y3Mesh), &                  ! SD%y%y3Mesh
                         DstDL=DatLoc(MD_u_CoupledKinematics, 1), &    ! MD%u%CoupledKinematics(1)
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_RD)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(RD_y_PortMotion, RD_Port_MD), &  ! RD%y%PortMotion(RD_Port_MD)
                         DstDL=DatLoc(MD_u_CoupledKinematics, 1), &    ! MD%u%CoupledKinematics(1)
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                         Active=Turbine%RD%p%NPort >= RD_Port_MD); if(Failed()) return

   case (Module_ExtPtfm)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ExtPtfm_y_ConnMesh), &           ! ExtPtfm%y%ConnMesh
                         DstDL=DatLoc(MD_u_CoupledKinematics, 1), &    ! MD%u%CoupledKinematics(1)
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_SrvD)

      if (FlexTopo_SrvDMoorDyn(Turbine%p_FAST, SrcMod%Ins)) call MapCustom(Mappings, Custom_SrvD_to_MD, SrcMod, DstMod)

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_Orca(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_Orca'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2

   ErrStat = ErrID_None
   ErrMsg = ''

   select case (SrcMod%ID)
   case (Module_ED)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_PlatformPtMesh), &          ! ED%y%PlatformPtMesh
                         DstDL=DatLoc(Orca_u_PtfmMesh), &              ! Orca%u%PtfmMesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_SD(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_SD'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: i, j

   ErrStat = ErrID_None
   ErrMsg = ''

   select case (SrcMod%ID)

   case (Module_AD)
      associate (AD_p_Rotor => Turbine%AD%p%Rotors(SrcMod%Ins))
         call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                            SrcDL=DatLoc(AD_y_GSLoad), &                  ! AD%y%rotors(SrcMod%Ins)%GSLoad
                            SrcDispDL=DatLoc(AD_u_GSMotion),&             ! AD%u%rotors(SrcMod%Ins)%GSMotion
                            DstDL=DatLoc(SD_u_LMesh), &                   ! SD%u(DstMod%Ins)%LMesh
                            DstDispDL=DatLoc(SD_y_y3Mesh),&               ! SD%y(DstMod%Ins)%y3Mesh
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2, &
                            Active=AD_p_Rotor%GSAero/=GSAero_none)
         if (Failed()) return
      end associate

   case (Module_ED)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(ED_y_PlatformPtMesh), &             ! ED%y%PlatformPtMesh
                         DstDL=DatLoc(SD_u_TPMesh, SrcMod%Ins), &         ! SD%u%TPMesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_FEAM)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(FEAM_y_PtFairleadLoad), &             ! FEAM%y%PtFairleadLoad, &
                       SrcDispDL=DatLoc(FEAM_u_PtFairleadDisplacement), & ! FEAM%u%PtFairleadDisplacement
                       DstDL=DatLoc(SD_u_LMesh), &                        ! SD%u%LMesh
                       DstDispDL=DatLoc(SD_y_y3Mesh), &                   ! SD%y%y3Mesh
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_HD)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(HydroDyn_y_Morison_Mesh), &          ! HD%y%Morison%Mesh
                       SrcDispDL=DatLoc(HydroDyn_u_Morison_Mesh), &      ! HD%u%Morison%Mesh
                       DstDL=DatLoc(SD_u_LMesh), &                       ! SD%u%LMesh
                       DstDispDL=DatLoc(SD_y_y2Mesh), &                  ! SD%y%y2Mesh
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(HydroDyn_y_WAMITMesh), &             ! HD%y%WAMITMesh
                       SrcDispDL=DatLoc(HydroDyn_u_WAMITMesh), &         ! HD%u%WAMITMesh
                       DstDL=DatLoc(SD_u_LMesh), &                       ! SD%u%LMesh
                       DstDispDL=DatLoc(SD_y_y2Mesh), &                  ! SD%y%y2Mesh
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_IceD)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(IceD_y_PointMesh), &                 ! IceD%y%PointMesh
                       SrcDispDL=DatLoc(IceD_u_PointMesh), &             ! IceD%u%PointMesh
                       DstDL=DatLoc(SD_u_LMesh), &                       ! SD%u%LMesh
                       DstDispDL=DatLoc(SD_y_y3Mesh), &                  ! SD%y%y3Mesh
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_IceF)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(IceFloe_y_iceMesh), &                ! IceFloe%y%iceMesh
                       SrcDispDL=DatLoc(IceFloe_u_iceMesh), &            ! IceFloe%u%iceMesh
                       DstDL=DatLoc(SD_u_LMesh), &                       ! SD%u%LMesh
                       DstDispDL=DatLoc(SD_y_y3Mesh), &                  ! SD%y%y3Mesh
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_MAP)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(MAP_y_ptFairleadLoad), &             ! MAP%y%PtFairleadLoad
                       SrcDispDL=DatLoc(MAP_u_PtFairDisplacement), &     ! MAP%u%PtFairDisplacement
                       DstDL=DatLoc(SD_u_LMesh), &                       ! SD%u%LMesh
                       DstDispDL=DatLoc(SD_y_y3Mesh), &                  ! SD%y%y3Mesh
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_MD)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(MD_y_CoupledLoads, 1), &             ! MD%y%CoupledLoads(1)
                       SrcDispDL=DatLoc(MD_u_CoupledKinematics, 1), &    ! MD%u%CoupledKinematics(1)
                       DstDL=DatLoc(SD_u_LMesh), &                       ! SD%u%LMesh
                       DstDispDL=DatLoc(SD_y_y3Mesh), &                  ! SD%y%y3Mesh
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_SlD)

      call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                       SrcDL=DatLoc(SlD_y_SoilMesh), &                   ! SlD%y%SoilMesh
                       SrcDispDL=DatLoc(SlD_u_SoilMesh), &               ! SlD%u%SoilMesh
                       DstDL=DatLoc(SD_u_LMesh), &                       ! SD%u%LMesh
                       DstDispDL=DatLoc(SD_y_y3Mesh), &                  ! SD%y%y3Mesh
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_SrvD)

      ! The ServoDyn instance acts on this SubDyn instance: any ServoDyn instance by the Standard rules, the one
      ! that names this SubDyn instance in the free-form input format
      if (FlexTopo_SrvDSubDyn(Turbine%p_FAST, SrcMod%Ins) == DstMod%Ins) then

         call MapCustom(Mappings, Custom_SrvD_to_SD, SrcMod, DstMod)

         ! Substructure Structural Controller
         do j = 1, Turbine%SrvD%p(SrcMod%Ins)%NumSStC
            call MapLoadMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                             SrcDL=DatLoc(SrvD_y_SStCLoadMesh, j), &         ! SrvD%y%SStCLoadMesh(j), &
                             SrcDispDL=DatLoc(SrvD_u_SStCMotionMesh, j), &   ! SrvD%u%SStCMotionMesh(j)
                             DstDL=DatLoc(SD_u_LMesh), &                     ! SD%u%LMesh
                             DstDispDL=DatLoc(SD_y_y3Mesh), &                ! SD%y%y3Mesh
                             ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return
         end do

      end if

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_SeaSt(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_SeaSt'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: i, j

   ErrStat = ErrID_None
   ErrMsg = ''

   select case (SrcMod%ID)

      ! No inputs to SeaState currently

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_SlD(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_SlD'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2

   ErrStat = ErrID_None
   ErrMsg = ''

   select case (SrcMod%ID)

   case (Module_SD)

      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                         SrcDL=DatLoc(SD_y_Y3Mesh), &                       ! SD%y%y3Mesh
                         DstDL=DatLoc(SlD_u_SoilMesh), &                    ! SlD%u%SoilMesh
                         ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine InitMappings_SrvD(Mappings, SrcMod, DstMod, Turbine, ErrStat, ErrMsg)
   type(MappingType), allocatable      :: Mappings(:)
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   type(FAST_TurbineType), intent(inout)  :: Turbine           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter    :: RoutineName = 'InitMappings_SrvD'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: i, j, iBld

   ErrStat = ErrID_None
   ErrMsg = ''

   select case (SrcMod%ID)

   case (Module_BD)

      ! Blade number of this BeamDyn instance. It is 0 for an instance that is not a blade of a rotor, which is possible
      ! in the free-form input format only: such an instance sends no root moments to the controller and carries no
      ! blade structural control
      iBld = Turbine%p_FAST%BDBldMap(SrcMod%Ins)

      call MapCustom(Mappings, Custom_BD_to_SrvD, SrcMod, DstMod, Active=iBld > 0)

      ! Blade Structural Controller
      if (iBld > 0) then
         do i = 1, Turbine%SrvD%p(DstMod%Ins)%NumBStC
            call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                               SrcDL=DatLoc(BD_y_BldMotion), &                      ! BD%y(SrcMod%Ins)%BldMotion
                               DstDL=DatLoc(SrvD_u_BStCMotionMesh, iBld, i), &      ! SrvD%u%BStCMotionMesh(iBld,i)
                               ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return
         end do
      end if

   case (Module_ED)

      call MapCustom(Mappings, Custom_ED_to_SrvD, SrcMod, DstMod)

      call MapVariable(Mappings, &
                       SrcMod=SrcMod, SrcDL=DatLoc(ED_y_BlPitch), &
                       DstMod=DstMod, DstDL=DatLoc(SrvD_u_BlPitch), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if (Failed()) return

      call MapVariable(Mappings, &
                       SrcMod=SrcMod, SrcDL=DatLoc(ED_y_BlPRate), &
                       DstMod=DstMod, DstDL=DatLoc(SrvD_u_BlPRate), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if (Failed()) return

      call MapVariable(Mappings, &
                       SrcMod=SrcMod, SrcDL=DatLoc(ED_y_Yaw), &
                       DstMod=DstMod, DstDL=DatLoc(SrvD_u_Yaw), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if (Failed()) return

      call MapVariable(Mappings, &
                       SrcMod=SrcMod, SrcDL=DatLoc(ED_y_YawRate), &
                       DstMod=DstMod, DstDL=DatLoc(SrvD_u_YawRate), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if (Failed()) return

      call MapVariable(Mappings, &
                       SrcMod=SrcMod, SrcDL=DatLoc(ED_y_HSS_Spd), &
                       DstMod=DstMod, DstDL=DatLoc(SrvD_u_HSS_Spd), &
                       ErrStat=ErrStat2, ErrMsg=ErrMsg2); if (Failed()) return

      ! Nacelle Structural Controller
      do j = 1, Turbine%SrvD%p(DstMod%Ins)%NumNStC
         call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                            SrcDL=DatLoc(ED_y_NacelleMotion), &          ! ED%y%NacelleMotion
                            DstDL=DatLoc(SrvD_u_NStCMotionMesh, j), &    ! SrvD%u%NStCMotionMesh(j)
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return
      end do

      ! Tower Structural Controller
      do j = 1, Turbine%SrvD%p(DstMod%Ins)%NumTStC
         call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                            SrcDL=DatLoc(ED_y_TowerLn2Mesh), &           ! ED%y%TowerMotion
                            DstDL=DatLoc(SrvD_u_TStCMotionMesh, j), &    ! SrvD%u%TStCMotionMesh(j)
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return
      end do

      ! Blade Structural Controller (if this ElastoDyn instance models its blades)
      do j = 1, Turbine%SrvD%p(DstMod%Ins)%NumBStC
         do i = 1, Turbine%ED%p(SrcMod%Ins)%NumBl
            call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                               SrcDL=DatLoc(ED_y_BladeLn2Mesh, i), &             ! ED%y%BladeLn2Mesh(i)
                               DstDL=DatLoc(SrvD_u_BStCMotionMesh, i, j), &      ! SrvD%u%BStCMotionMesh(i, j)
                               Active=(.not. Turbine%ED%p(SrcMod%Ins)%BD4Blades), &
                               ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return
         end do
      end do

      ! Substructure Structural Controller (if not using SubDyn)
      do j = 1, Turbine%SrvD%p(DstMod%Ins)%NumSStC
         call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                            SrcDL=DatLoc(ED_y_PlatformPtMesh), &                 ! ED%y%PlatformPtMesh
                            DstDL=DatLoc(SrvD_u_SStCMotionMesh, j), &            ! SrvD%u%SStCMotionMesh(j)
                            Active=FlexTopo_SrvDOnPlatform(Turbine%p_FAST, Turbine%p_FAST%CompSub, DstMod%Ins), &   ! ED Substructure
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return
      end do

      ! Map ED platform motion to SrvD
      call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                            SrcDL=DatLoc(ED_y_PlatformPtMesh), &                 ! ED%y%PlatformPtMesh
                            DstDL=DatLoc(SrvD_u_PtfmMotionMesh), &               ! SrvD%u%PtfmMotionMesh
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return

   case (Module_SED)

      call MapCustom(Mappings, Custom_SED_to_SrvD, SrcMod=SrcMod, DstMod=DstMod)

   case (Module_IfW)

      call MapCustom(Mappings, Custom_IfW_to_SrvD, SrcMod=SrcMod, DstMod=DstMod)

   case (Module_SD)

      ! Substructure Structural Controller
      do j = 1, Turbine%SrvD%p(DstMod%Ins)%NumSStC
         call MapMotionMesh(Turbine, Mappings, SrcMod=SrcMod, DstMod=DstMod, &
                            SrcDL=DatLoc(SD_y_y3Mesh), &               ! SD%y%y3Mesh
                            DstDL=DatLoc(SrvD_u_SStCMotionMesh, j), &  ! SrvD%u%SStCMotionMesh(j)
                            Active=FlexTopo_SrvDSubDyn(Turbine%p_FAST, DstMod%Ins) == SrcMod%Ins, &
                            ErrStat=ErrStat2, ErrMsg=ErrMsg2); if(Failed()) return
      end do

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine MapLoadMesh(Turbine, Mappings, SrcMod, SrcDL, SrcDispDL, &
                       DstMod, DstDL, DstDispDL, ErrStat, ErrMsg, Active)
   type(FAST_TurbineType), target                  :: Turbine
   type(MappingType), allocatable, intent(inout)   :: Mappings(:)
   type(ModDataType), intent(inout)                :: SrcMod, DstMod
   type(DatLoc), intent(in)                        :: SrcDL, DstDL
   type(DatLoc), intent(in)                        :: SrcDispDL, DstDispDL
   integer(IntKi), intent(out)                     :: ErrStat
   character(*), intent(out)                       :: ErrMsg
   logical, optional, intent(in)                   :: Active

   character(*), parameter                :: RoutineName = 'MapLoadMesh'
   integer(IntKi)                         :: ErrStat2
   character(ErrMsgLen)                   :: ErrMsg2
   type(MappingType)                      :: Mapping
   type(MeshType), pointer                :: SrcMesh, SrcDispMesh
   type(MeshType), pointer                :: DstMesh, DstDispMesh
   type(MeshType)                         :: DstMotionMesh

   ErrStat = ErrID_None
   ErrMsg = ''

   ! If active argument is set to false, return
   if (present(Active)) then
      if (.not. Active) return
   end if

   ! Free-form input format: this pair of modules is wired by the connection table
   if (Turbine%m_FAST%FlexSuppressMesh) return

   ! Get mesh pointers (DstDispMesh may be found in Input for some modules: ExtLd)
   call FAST_OutputMeshPointer(SrcMod, Turbine, SrcDL, SrcMesh, ErrStat2, ErrMsg2); if (Failed()) return
   call FAST_InputMeshPointer(SrcMod, Turbine, SrcDispDL, SrcDispMesh, INPUT_CURR, ErrStat2, ErrMsg2); if (Failed()) return
   call FAST_InputMeshPointer(DstMod, Turbine, DstDL, DstMesh, INPUT_CURR, ErrStat2, ErrMsg2); if (Failed()) return
   call FAST_OutputMeshPointer(DstMod, Turbine, DstDispDL, DstDispMesh, ErrStat2, ErrMsg2)
   if (ErrStat2 == ErrID_Fatal) call FAST_InputMeshPointer(DstMod, Turbine, DstDispDL, DstDispMesh, INPUT_CURR, ErrStat2, ErrMsg2)
   if (Failed()) return

   ! If any meshes aren't committed, return
   if (.not. (SrcMesh%committed .and. DstMesh%committed .and. SrcDispMesh%committed .and. DstDispMesh%committed)) return

   ! Check that all meshes in mapping have nonzero identifiers
   if (SrcMesh%ID == 0) then
      call SetErrStat(ErrID_Fatal, 'SrcMesh "'//trim(FAST_OutputFieldName(SrcMod, SrcDL))//'" not in module variables', &
                      ErrStat, ErrMsg, RoutineName)
      return
   else if (SrcDispMesh%ID == 0) then
      call SetErrStat(ErrID_Fatal, 'SrcDispMesh "'//trim(FAST_InputFieldName(SrcMod, SrcDispDL))//'" not in module variables', &
                      ErrStat, ErrMsg, RoutineName)
      return
   else if (DstMesh%ID == 0) then
      call SetErrStat(ErrID_Fatal, 'DstMesh "'//trim(FAST_InputFieldName(DstMod, DstDL))//'" not in module variables', &
                      ErrStat, ErrMsg, RoutineName)
      return
   else if (DstDispMesh%ID == 0) then
      call SetErrStat(ErrID_Fatal, 'DstDispMesh "'//trim(FAST_OutputFieldName(DstMod, DstDispDL))//'" not in module variables', &
                      ErrStat, ErrMsg, RoutineName)
      return
   end if

   ! Create mapping description
   Mapping%Desc = trim(FAST_OutputFieldName(SrcMod, SrcDL))//" -> "// &
                  trim(FAST_InputFieldName(DstMod, DstDL))// &
                  " ["//trim(FAST_InputFieldName(SrcMod, SrcDispDL))// &
                  " @ "//trim(FAST_OutputFieldName(DstMod, DstDispDL))//"]"

   ! Initialize mapping structure
   Mapping%MapType = Map_LoadMesh
   Mapping%iModSrc = SrcMod%iMod
   Mapping%SrcModID = SrcMod%ID
   Mapping%SrcIns = SrcMod%Ins
   Mapping%iModDst = DstMod%iMod
   Mapping%DstModID = DstMod%ID
   Mapping%DstIns = DstMod%Ins
   Mapping%SrcDL = SrcDL
   Mapping%SrcDispDL = SrcDispDL
   Mapping%DstDL = DstDL
   Mapping%DstDispDL = DstDispDL
   Mapping%XfrType = MeshTransferType(SrcMesh, DstMesh)

   ! Create mesh mapping
   call MeshMapCreate(SrcMesh, DstMesh, Mapping%MeshMap, ErrStat2, ErrMsg2); if (Failed()) return

   ! Create a copy of destination mesh in mapping for load summation
   call MeshCopy(DstMesh, Mapping%TmpLoadMesh, MESH_NEWCOPY, ErrStat2, ErrMsg2); if (Failed()) return

   ! Set VF_Mapping on variables in this mapping
   call SetMapVarFlags(Mapping, SrcMod, DstMod)

   ! If the destination displacement mesh is not a sibling of the load mesh
   Mapping%DstUsesSibling = IsSiblingMesh(DstMesh, DstDispMesh)
   if (.not. Mapping%DstUsesSibling) then

      ! Indicate non-sibling destination displacement mesh in description
      Mapping%Desc = trim(Mapping%Desc)//'*'

      ! Create temporary motion mesh as cousin of load mesh, this will be used for an intermediate transfer
      ! of the destination motion to the destination load locations
      call MeshCopy(SrcMesh=DstMesh, &
                    DestMesh=Mapping%TmpMotionMesh, &
                    CtrlCode=MESH_COUSIN, &
                    IOS=COMPONENT_OUTPUT, &
                    TranslationDisp=.true., &
                    Orientation=.true., &
                    RotationVel=.true., &
                    TranslationVel=.true., &
                    RotationAcc=.true., &
                    TranslationAcc=.true., &
                    ErrStat=ErrStat2, &
                    ErrMess=ErrMsg2)
      if (Failed()) return

      ! Determine transfer/linearization type for this auxiliary transfer
      Mapping%XfrTypeAux = MeshTransferType(DstDispMesh, Mapping%TmpMotionMesh)

      ! Create motion mapping from destination displacement to temporary motion mesh
      call MeshMapCreate(DstDispMesh, Mapping%TmpMotionMesh, Mapping%MeshMapAux, ErrStat2, ErrMsg2); if (Failed()) return

   end if

   ! Add mapping to array of mappings
   call AppendMapping(Mappings, Mapping)

contains
   logical function Failed()
      Failed = ErrStat2 >= AbortErrLev
      if (Failed) call SetErrStat(ErrStat2, trim(ErrMsg2)//" ("//trim(Mapping%Desc)//")", ErrStat, ErrMsg, RoutineName)
   end function

   ! IsSiblingMesh returns true if MeshB is a sibling of MeshA
   ! (can't just check pointers as they won't match after restart,
   ! also there can only be one sibling mesh so doesn't work for cousins)
   pure logical function IsSiblingMesh(MeshA, MeshB)
      type(MeshType), intent(in) :: MeshA, MeshB
      integer(IntKi)             :: i, j
      IsSiblingMesh = .false.
      if (MeshA%Nnodes /= MeshB%Nnodes) return
      if (any(MeshA%Position /= MeshB%Position)) return
      if (any(MeshA%RefOrientation /= MeshB%RefOrientation)) return
      do i = 1, NELEMKINDS
         if (MeshA%ElemTable(i)%nelem /= MeshB%ElemTable(i)%nelem) return
         if (MeshA%ElemTable(i)%XElement /= MeshB%ElemTable(i)%XElement) return
         do j = 1, MeshA%ElemTable(i)%nelem
            if (any(MeshA%ElemTable(i)%Elements(j)%ElemNodes /= MeshB%ElemTable(i)%Elements(j)%ElemNodes)) return
         end do
      end do
      IsSiblingMesh = .true.
   end function
end subroutine


subroutine MapMotionMesh(Turbine, Mappings, SrcMod, SrcDL, DstMod, DstDL, ErrStat, ErrMsg, Active)
   type(FAST_TurbineType), target                  :: Turbine
   type(MappingType), allocatable, intent(inout)   :: Mappings(:)
   type(ModDataType), intent(inout)                :: SrcMod, DstMod
   type(DatLoc), intent(in)                        :: SrcDL, DstDL
   integer(IntKi), intent(out)                     :: ErrStat
   character(*), intent(out)                       :: ErrMsg
   logical, optional, intent(in)                   :: Active

   character(*), parameter                :: RoutineName = 'MapMotionMesh'
   integer(IntKi)                         :: ErrStat2
   character(ErrMsgLen)                   :: ErrMsg2
   type(MappingType)                      :: Mapping
   type(MeshType), pointer                :: SrcMesh, DstMesh

   ErrStat = ErrID_None
   ErrMsg = ''

   ! If active argument is set to false, return
   if (present(Active)) then
      if (.not. Active) return
   end if

   ! Free-form input format: this pair of modules is wired by the connection table
   if (Turbine%m_FAST%FlexSuppressMesh) return

   ! Get mesh pointers
   call FAST_OutputMeshPointer(SrcMod, Turbine, SrcDL, SrcMesh, ErrStat2, ErrMsg2); if (Failed()) return
   call FAST_InputMeshPointer(DstMod, Turbine, DstDL, DstMesh, INPUT_CURR, ErrStat2, ErrMsg2); if (Failed()) return

   ! If source or destination meshes aren't commited, return
   if (.not. (SrcMesh%committed .and. DstMesh%committed)) return

   ! Check that all meshes in mapping have nonzero identifiers
   if (SrcMesh%ID == 0) then
      call SetErrStat(ErrID_Fatal, 'SrcMesh "'//trim(FAST_OutputFieldName(SrcMod, SrcDL))//'" not in module variables', &
                      ErrStat, ErrMsg, RoutineName)
      return
   else if (DstMesh%ID == 0) then
      call SetErrStat(ErrID_Fatal, 'DstMesh "'//trim(FAST_InputFieldName(DstMod, DstDL))//'" not in module variables', &
                      ErrStat, ErrMsg, RoutineName)
      return
   end if

   ! Create mapping description
   Mapping%Desc = trim(FAST_OutputFieldName(SrcMod, SrcDL))//" -> "// &
                  trim(FAST_InputFieldName(DstMod, DstDL))

   ! Initialize mapping structure
   Mapping%MapType = Map_MotionMesh
   Mapping%iModSrc = SrcMod%iMod
   Mapping%SrcModID = SrcMod%ID
   Mapping%SrcIns = SrcMod%Ins
   Mapping%iModDst = DstMod%iMod
   Mapping%DstModID = DstMod%ID
   Mapping%DstIns = DstMod%Ins
   Mapping%SrcDL = SrcDL
   Mapping%DstDL = DstDL
   Mapping%XfrType = MeshTransferType(SrcMesh, DstMesh)

   ! Set VF_Mapping on variables in this mapping
   call SetMapVarFlags(Mapping, SrcMod, DstMod)

   ! Create mesh mapping
   call MeshMapCreate(SrcMesh, DstMesh, Mapping%MeshMap, ErrStat2, ErrMsg2); if (Failed()) return

   ! Add mapping to array of mappings
   call AppendMapping(Mappings, Mapping)

contains
   logical function Failed()
      Failed = ErrStat2 >= AbortErrLev
      if (Failed) call SetErrStat(ErrStat2, trim(ErrMsg2)//" ("//trim(Mapping%Desc)//")", ErrStat, ErrMsg, RoutineName)
   end function
end subroutine


subroutine MapVariable(Mappings, SrcMod, SrcDL, DstMod, DstDL, ErrStat, ErrMsg, Active)
   type(MappingType), allocatable, intent(inout)   :: Mappings(:)
   type(ModDataType), intent(inout)                :: SrcMod, DstMod
   type(DatLoc), intent(in)                        :: SrcDL, DstDL
   integer(IntKi), intent(out)                     :: ErrStat
   character(*), intent(out)                       :: ErrMsg
   logical, optional, intent(in)                   :: Active
   type(MappingType)                               :: Mapping
   integer(IntKi)                                  :: iVarSrc, iVarDst

   ErrStat = ErrID_None
   ErrMsg = ''

   if (present(Active)) then
      if (.not. Active) return
   end if

   ! Get source and destination variable indices
   iVarSrc = MV_FindVarDatLoc(SrcMod%Vars%y, SrcDL)
   iVarDst = MV_FindVarDatLoc(DstMod%Vars%u, DstDL)

   ! If either variable index is zero, return error
   if (iVarSrc == 0) then
      ErrStat = ErrID_Fatal
      ErrMsg = "Source variable "//trim(Num2LStr(SrcDL%Num))//" in module '"//trim(SrcMod%Abbr)//"' is not active"
      return
   else if (iVarDst == 0) then
      ErrStat = ErrID_Fatal
      ErrMsg = "Destination variable "//trim(Num2LStr(DstDL%Num))//" in module '"//trim(DstMod%Abbr)//"' is not active"
      return
   end if

   ! Create mapping description
   Mapping%Desc = trim(FAST_OutputFieldName(SrcMod, SrcDL))//" -> "// &
                  trim(FAST_InputFieldName(DstMod, DstDL))

   ! Verify that variables have compatible sizes
   ! If source variable has size 1, it can be mapped to multiple destination variables
   if ((SrcMod%Vars%y(iVarSrc)%Num > 1) .and. &
       (SrcMod%Vars%y(iVarSrc)%Num /= DstMod%Vars%u(iVarDst)%Num)) then
      ErrStat = ErrID_Fatal
      ErrMsg = "Variables in mapping '"//trim(Mapping%Desc)//"' have incompatible sizes"
      return
   end if

   ! Initialize mapping structure
   Mapping%MapType = Map_Variable
   Mapping%iModSrc = SrcMod%iMod
   Mapping%iModDst = DstMod%iMod
   Mapping%SrcModID = SrcMod%ID
   Mapping%DstModID = DstMod%ID
   Mapping%SrcIns = SrcMod%Ins
   Mapping%DstIns = DstMod%Ins
   Mapping%SrcDL = SrcDL
   Mapping%DstDL = DstDL

   ! Set VF_Mapping on variables in this mapping
   call SetMapVarFlags(Mapping, SrcMod, DstMod)

   ! Copy source and destination variables and modify for packing/unpacking
   Mapping%SrcVar = SrcMod%Vars%y(iVarSrc)
   Mapping%DstVar = DstMod%Vars%u(iVarDst)
   Mapping%SrcVar%iLoc = [1, Mapping%SrcVar%Num]
   Mapping%DstVar%iLoc = [1, Mapping%DstVar%Num]

   ! Allocate variable data storage
   call AllocAry(Mapping%VarData, max(Mapping%SrcVar%Num, Mapping%DstVar%Num), "VarData", ErrStat, ErrMsg)

   ! Add mapping to array of mappings
   call AppendMapping(Mappings, Mapping)
end subroutine


!> MapCustom creates a custom mapping that is not included in linearization.
!! Each custom mapping needs an entry in FAST_InputSolve to actually perform the transfer.
subroutine MapCustom(Mappings, Desc, SrcMod, DstMod, i, DstDL, Active)
   type(MappingType), allocatable, intent(inout)   :: Mappings(:)
   character(*), intent(in)                        :: Desc
   type(ModDataType), intent(inout)                :: SrcMod, DstMod
   integer(IntKi), optional, intent(in)            :: i
   type(DatLoc), optional, intent(in)              :: DstDL
   logical, optional, intent(in)                   :: Active
   type(MappingType)                               :: Mapping

   if (present(Active)) then
      if (.not. Active) return
   end if

   ! Initialize mapping structure
   Mapping%Desc = Desc
   Mapping%MapType = Map_Custom
   Mapping%iModSrc = SrcMod%iMod
   Mapping%iModDst = DstMod%iMod
   Mapping%SrcModID = SrcMod%ID
   Mapping%DstModID = DstMod%ID
   Mapping%SrcIns = SrcMod%Ins
   Mapping%DstIns = DstMod%Ins
   if (present(i)) Mapping%i = i
   if (present(DstDL)) Mapping%DstDL = DstDL

   ! Add mapping to array of mappings
   call AppendMapping(Mappings, Mapping)
end subroutine


! Append mapping to array of mappings
subroutine AppendMapping(Mappings, Mapping)
   type(MappingType), allocatable, intent(inout)   :: Mappings(:)
   type(MappingType), intent(in)                   :: Mapping
   type(MappingType), allocatable                  :: MappingsTmp(:)

   if (allocated(Mappings)) then
      call move_alloc(Mappings, MappingsTmp)
      allocate(Mappings(size(MappingsTmp) + 1))
      Mappings(:size(MappingsTmp)) = MappingsTmp
      Mappings(size(Mappings)) = Mapping
   else
      allocate(Mappings(1), source=Mapping)
   end if
end subroutine


subroutine SetMapVarFlags(Mapping, SrcMod, DstMod)
   type(MappingType), intent(in)          :: Mapping
   type(ModDataType), intent(inout)       :: SrcMod, DstMod
   integer(IntKi)                         :: i

   ! Set mapping flag on source variables
   do i = 1, size(SrcMod%Vars%y)
      associate (Var => SrcMod%Vars%y(i))
         if (MV_EqualDL(Mapping%SrcDL, Var%DL)) call MV_SetFlags(Var, VF_Mapping)
      end associate
   end do

   ! Set mapping flag on destination variables
   do i = 1, size(DstMod%Vars%u)
      associate (Var => DstMod%Vars%u(i))
         if (MV_EqualDL(Mapping%DstDL, Var%DL)) call MV_SetFlags(Var, VF_Mapping)
      end associate
   end do

   ! If this a load mesh mapping
   if (Mapping%MapType == Map_LoadMesh) then

      ! Set mapping flag on source displacement mesh variables
      do i = 1, size(SrcMod%Vars%u)
         associate (Var => SrcMod%Vars%u(i))
            if (MV_EqualDL(Mapping%SrcDispDL, Var%DL)) then
               select case (Var%Field)
               case (FieldTransDisp)
                  call MV_SetFlags(Var, VF_Mapping)
               end select
            end if
         end associate
      end do

      ! Set mapping flag on destination displacement mesh variables
      do i = 1, size(DstMod%Vars%y)
         associate (Var => DstMod%Vars%y(i))
            if (MV_EqualDL(Mapping%DstDispDL, Var%DL)) then
               select case (Var%Field)
               case (FieldTransDisp, FieldOrientation)
                  call MV_SetFlags(Var, VF_Mapping)
               end select
            end if
         end associate
      end do
   end if

end subroutine


function MeshTransferType(SrcMesh, DstMesh) result(XfrType)
   type(MeshType), intent(in) :: SrcMesh, DstMesh
   integer(IntKi)             :: XfrType
   if ((SrcMesh%ElemTable(ELEMENT_POINT)%nelem > 0) .and. (DstMesh%ElemTable(ELEMENT_POINT)%nelem > 0)) then
      XfrType = Xfr_Point_to_Point
   else if ((SrcMesh%ElemTable(ELEMENT_POINT)%nelem > 0) .and. (DstMesh%ElemTable(ELEMENT_LINE2)%nelem > 0)) then
      XfrType = Xfr_Point_to_Line2
   else if ((SrcMesh%ElemTable(ELEMENT_LINE2)%nelem > 0) .and. (DstMesh%ElemTable(ELEMENT_POINT)%nelem > 0)) then
      XfrType = Xfr_Line2_to_Point
   else if ((SrcMesh%ElemTable(ELEMENT_LINE2)%nelem > 0) .and. (DstMesh%ElemTable(ELEMENT_LINE2)%nelem > 0)) then
      XfrType = Xfr_Line2_to_Line2
   else
      XfrType = Xfr_Invalid
   end if
end function


subroutine FAST_LinearizeMappings(ModGlue, Mappings, Turbine, ErrStat, ErrMsg)
   type(ModGlueType), intent(inout)                :: ModGlue     !< Glue module data
   type(MappingType), intent(inout)                :: Mappings(:) !< Variable mappings
   type(FAST_TurbineType), target, intent(inout)   :: Turbine     !< Turbine type
   integer(IntKi), intent(out)                     :: ErrStat
   character(*), intent(out)                       :: ErrMsg

   character(*), parameter       :: RoutineName = 'FAST_LinearizeMappings'
   integer(IntKi)                :: ErrStat2
   character(ErrMsgLen)          :: ErrMsg2
   integer(IntKi)                :: iGluSrc(2), iGluDst(2), nLocSrc, nLocDst
   integer(IntKi)                :: i, j, k
   type(MeshType), pointer       :: SrcMesh, DstMesh
   type(MeshType), pointer       :: SrcDispMesh, DstDispMesh

   ErrStat = ErrID_None
   ErrMsg = ''

   ! Exit function if dUdy and dUdu aren't allocated
   if (.not. (allocated(ModGlue%Lin%dUdy) .and. allocated(ModGlue%Lin%dUdu))) return

   ! Initialize dUdy to zero
   ModGlue%Lin%dUdy = 0.0_R8Ki

   ! Initialize dUdu to identity matrix
   call Eye2D(ModGlue%Lin%dUdu, ErrStat2, ErrMsg2); if (Failed()) return

   ! Loop through variable maps
   do i = 1, size(ModGlue%VarMaps)

      associate (ModMap => ModGlue%VarMaps(i), &
                 Mapping => Mappings(ModGlue%VarMaps(i)%iMapping), &
                 ModSrc => ModGlue%ModData(ModGlue%VarMaps(i)%iModSrc), &
                 ModDst => ModGlue%ModData(ModGlue%VarMaps(i)%iModDst))

         ! Select based on type of mapping
         select case (Mapping%MapType)

         case (Map_Variable)

            ! Get source and destination indices, skip if no variable index for either
            if (ModMap%iVarSrc(1) == 0 .or. ModMap%iVarDst(1) == 0) cycle
            iGluSrc = ModSrc%Vars%y(ModMap%iVarSrc(1))%iGlu
            iGluDst = ModDst%Vars%u(ModMap%iVarDst(1))%iGlu

            ! Get number of source and destination locations
            nLocSrc = iGluSrc(2) - iGluSrc(1) + 1
            nLocDst = iGluDst(2) - iGluDst(1) + 1

            ! If source has multiple locations, destination must have same number, connect 1-to-1
            ! MapVariable checks that variables have same number if nLocSrc > 1
            if (nLocSrc > 1) then
               do k = 0, nLocDst - 1
                  ModGlue%Lin%dUdy(iGluDst(1) + k, iGluSrc(1) + k) = -1.0_R8Ki
               end do
            else if (nLocDst == 1) then
               ! Source and destination have one location
               ModGlue%Lin%dUdy(iGluDst(1), iGluSrc(1)) = -1.0_R8Ki
            else
               ! One source location to many destination locations
               ModGlue%Lin%dUdy(iGluDst(1):iGluDst(2), iGluSrc(1)) = -1.0_R8Ki
            end if

         case (Map_MotionMesh)

            ! Get source and destination meshes
            call FAST_OutputMeshPointer(ModSrc, Turbine, Mapping%SrcDL, SrcMesh, ErrStat2, ErrMsg2); if (Failed()) return
            call FAST_InputMeshPointer(ModDst, Turbine, Mapping%DstDL, DstMesh, INPUT_CURR, ErrStat2, ErrMsg2); if (Failed()) return

            ! Perform linearization based on transfer type
            call LinearizeMeshTransfer(Mapping%XfrType, SrcMesh, DstMesh, Mapping%MeshMap); if (Failed()) return

            ! Copy linearization matrices to global dUdy matrix
            call Assemble_dUdy_Motions(Mapping, ModMap, ModSrc%Vars, ModDst%Vars, ModGlue%Lin%dUdy)

            ! Copy linearization matrices to global dUdu matrix
            call Assemble_dUdu_Motions(Mapping, ModMap, ModSrc%Vars, ModDst%Vars, ModGlue%Lin%dUdu)

         case (Map_LoadMesh)

            ! Get source and destination load meshes
            call FAST_OutputMeshPointer(ModSrc, Turbine, Mapping%SrcDL, SrcMesh, ErrStat2, ErrMsg2); if (Failed()) return
            call FAST_InputMeshPointer(ModDst, Turbine, Mapping%DstDL, DstMesh, INPUT_CURR, ErrStat2, ErrMsg2); if (Failed()) return

            ! Get source and destination displacement meshes (DstDispMesh must be in output)
            call FAST_InputMeshPointer(ModSrc, Turbine, Mapping%SrcDispDL, SrcDispMesh, INPUT_CURR, ErrStat2, ErrMsg2); if (Failed()) return
            call FAST_OutputMeshPointer(ModDst, Turbine, Mapping%DstDispDL, DstDispMesh, ErrStat2, ErrMsg2); if (Failed()) return

            ! If DstDispMesh is a sibling of DstMesh
            if (Mapping%DstUsesSibling) then

               ! Linearize the load mesh transfer
               call LinearizeMeshTransfer(Mapping%XfrType, SrcMesh, DstMesh, Mapping%MeshMap, SrcDispMesh, DstDispMesh); if (Failed()) return

            else

               ! Transfer destination displacement mesh to temporary motion mesh (cousin of destination load mesh)
               call TransferMesh(Mapping%XfrTypeAux, DstDispMesh, Mapping%TmpMotionMesh, Mapping%MeshMapAux, ErrStat=ErrStat2, ErrMsg=ErrMsg2); if (Failed()) return

               ! Linearize the motion mesh transfer
               call LinearizeMeshTransfer(Mapping%XfrTypeAux, DstDispMesh, Mapping%TmpMotionMesh, Mapping%MeshMapAux); if (Failed()) return

               ! Linearize the load mesh transfer
               call LinearizeMeshTransfer(Mapping%XfrType, SrcMesh, DstMesh, Mapping%MeshMap, SrcDispMesh, Mapping%TmpMotionMesh); if (Failed()) return

            end if

            ! Copy linearization matrices to global dUdy matrix
            call Assemble_dUdy_Loads(Mapping, ModMap, ModSrc%Vars, ModDst%Vars, ModGlue%Lin%dUdy)

            ! Copy linearization matrices to global dUdu matrix
            call Assemble_dUdu_Loads(Mapping, ModMap, ModSrc%Vars, ModDst%Vars, ModGlue%Lin%dUdu)

         end select

      end associate

   end do

contains

   ! LinearizeMeshTransfer calls the specific linearization function based on
   ! transfer type (Point_to_Point, Point_to_Line2, etc.)
   subroutine LinearizeMeshTransfer(Typ, Src, Dst, MeshMap, SrcDisp, DstDisp)
      integer(IntKi), intent(in)             :: Typ
      type(MeshType), intent(in)             :: Src, Dst
      type(MeshMapType), intent(inout)       :: MeshMap
      type(MeshType), optional, intent(in)   :: SrcDisp, DstDisp
      select case (Typ)
      case (Xfr_Point_to_Point)
         call Linearize_Point_to_Point(Src, Dst, MeshMap, ErrStat2, ErrMsg2, SrcDisp, DstDisp)
      case (Xfr_Point_to_Line2)
         call Linearize_Point_to_Line2(Src, Dst, MeshMap, ErrStat2, ErrMsg2, SrcDisp, DstDisp)
      case (Xfr_Line2_to_Point)
         call Linearize_Line2_to_Point(Src, Dst, MeshMap, ErrStat2, ErrMsg2, SrcDisp, DstDisp)
      case (Xfr_Line2_to_Line2)
         call Linearize_Line2_to_Line2(Src, Dst, MeshMap, ErrStat2, ErrMsg2, SrcDisp, DstDisp)
      case default
         ErrStat2 = ErrID_Fatal
         ErrMsg2 = "LinearizeMeshTransfer: unknown transfer type: "//Num2LStr(Typ)
      end select
   end subroutine

   subroutine Assemble_dUdu_Motions(Mapping, ModMap, VarsSrc, VarsDst, dUdu)
      type(MappingType), intent(in) :: Mapping
      type(VarMapType), intent(in)  :: ModMap
      type(ModVarsType), intent(in) :: VarsSrc, VarsDst
      real(R8Ki), intent(inout)     :: dUdu(:, :)

      ! Effect of input Translation Displacement on input Translation Velocity
      if (allocated(Mapping%MeshMap%dM%tv_uD)) then
         call SumBlock(VarsDst%u, ModMap%iVarDst(FieldTransDisp), VarsDst%u, ModMap%iVarDst(FieldTransVel), Mapping%MeshMap%dM%tv_uD, dUdu)
      end if

      ! Effect of input Translation Displacement on input Translation Acceleration
      if (allocated(Mapping%MeshMap%dM%ta_uD)) then
         call SumBlock(VarsDst%u, ModMap%iVarDst(FieldTransDisp), VarsDst%u, ModMap%iVarDst(FieldTransAcc), Mapping%MeshMap%dM%ta_uD, dUdu)
      end if

   end subroutine

   subroutine Assemble_dUdu_Loads(Mapping, ModMap, VarsSrc, VarsDst, dUdu)
      type(MappingType), intent(in) :: Mapping
      type(VarMapType), intent(in)  :: ModMap
      type(ModVarsType), intent(in) :: VarsSrc, VarsDst
      real(R8Ki), intent(inout)     :: dUdu(:, :)

      ! Effect of input Translation Displacement on input Moments
      if (allocated(Mapping%MeshMap%dM%M_uS)) then
         call SumBlock(VarsSrc%u, ModMap%iVarSrcDisp(FieldTransDisp), VarsDst%u, ModMap%iVarDst(FieldMoment), Mapping%MeshMap%dM%M_uS, dUdu)
      end if
   end subroutine

   !> Assemble_dUdy_Loads assembles the linearization matrices for transfer of
   !! load fields between two meshes. It sets the following block matrix, which
   !! is the dUdy block for transfering output (source) mesh  to the input
   !! (destination) mesh :
   !! M = -| M_li   0    | * M_mi | F^S |
   !!      | M_fm   M_li |        | M^S |
   subroutine Assemble_dUdy_Loads(Mapping, ModMap, VarsSrc, VarsDst, dUdy)
      type(MappingType), intent(inout) :: Mapping
      type(VarMapType), intent(in)     :: ModMap
      type(ModVarsType), intent(in)    :: VarsSrc, VarsDst
      real(R8Ki), intent(inout)        :: dUdy(:, :)

      ! Load identity
      if (allocated(Mapping%MeshMap%dM%li)) then
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldForce), VarsDst%u, ModMap%iVarDst(FieldForce), Mapping%MeshMap%dM%li, dUdy)
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldMoment), VarsDst%u, ModMap%iVarDst(FieldMoment), Mapping%MeshMap%dM%li, dUdy)
      end if

      ! Force to Moment
      if (allocated(Mapping%MeshMap%dM%m_f)) then
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldForce), VarsDst%u, ModMap%iVarDst(FieldMoment), Mapping%MeshMap%dM%m_f, dUdy)
      end if

      ! Destination Translation Displacement to Moment
      if (allocated(Mapping%MeshMap%dM%m_uD)) then
         if (Mapping%DstUsesSibling) then
            ! Direct transfer
            call SumBlock(VarsDst%y, ModMap%iVarDstDisp(FieldTransDisp), VarsDst%u, ModMap%iVarDst(FieldMoment), Mapping%MeshMap%dM%m_uD, dUdy)
         else
            ! Compose linearization of motion and loads
            Mapping%TmpMatrix = matmul(Mapping%MeshMap%dM%m_uD, Mapping%MeshMapAux%dM%mi)
            call SumBlock(VarsDst%y, ModMap%iVarDstDisp(FieldTransDisp), VarsDst%u, ModMap%iVarDst(FieldMoment), Mapping%TmpMatrix, dUdy)
            Mapping%TmpMatrix = matmul(Mapping%MeshMap%dM%m_uD, Mapping%MeshMapAux%dM%fx_p)
            call SumBlock(VarsDst%y, ModMap%iVarDstDisp(FieldOrientation), VarsDst%u, ModMap%iVarDst(FieldMoment), Mapping%TmpMatrix, dUdy)
         end if
      end if
   end subroutine

   !> Assemble_dUdy_Motions assembles the linearization matrices for transfer of
   !! motion fields between two meshes. It set the following block matrix, which
   !! is the dUdy block for transfering output (source) mesh  to the input
   !! (destination) mesh :
   !! M = -| M_mi      M_f_p   0      0         0      0     |
   !!      | 0         M_mi    0      0         0      0     |
   !!      | M_tv_uS   0       M_mi   M_f_p     0      0     |
   !!      | 0         0       0      M_mi      0      0     |
   !!      | M_ta_uS   0       0      M_ta_rv   M_mi   M_f_p |
   !!      | 0         0       0      0         0      M_mi  |
   !! where the matrices correspond to
   !! u^S, theta^S, v^S, omega^S, a^S, alpha^S
   subroutine Assemble_dUdy_Motions(Mapping, ModMap, VarsSrc, VarsDst, dUdy)
      type(MappingType), intent(in) :: Mapping
      type(VarMapType), intent(in)  :: ModMap
      type(ModVarsType), intent(in) :: VarsSrc, VarsDst
      real(R8Ki), intent(inout)     :: dUdy(:, :)

      ! Motion identity
      if (allocated(Mapping%MeshMap%dM%mi)) then
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldTransDisp), VarsDst%u, ModMap%iVarDst(FieldTransDisp), Mapping%MeshMap%dM%mi, dUdy)
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldOrientation), VarsDst%u, ModMap%iVarDst(FieldOrientation), Mapping%MeshMap%dM%mi, dUdy)
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldTransVel), VarsDst%u, ModMap%iVarDst(FieldTransVel), Mapping%MeshMap%dM%mi, dUdy)
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldAngularVel), VarsDst%u, ModMap%iVarDst(FieldAngularVel), Mapping%MeshMap%dM%mi, dUdy)
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldTransAcc), VarsDst%u, ModMap%iVarDst(FieldTransAcc), Mapping%MeshMap%dM%mi, dUdy)
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldAngularAcc), VarsDst%u, ModMap%iVarDst(FieldAngularAcc), Mapping%MeshMap%dM%mi, dUdy)
      end if

      ! Rotation to Translation
      if (allocated(Mapping%MeshMap%dM%fx_p)) then
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldOrientation), VarsDst%u, ModMap%iVarDst(FieldTransDisp), Mapping%MeshMap%dM%fx_p, dUdy)
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldAngularVel), VarsDst%u, ModMap%iVarDst(FieldTransVel), Mapping%MeshMap%dM%fx_p, dUdy)
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldAngularAcc), VarsDst%u, ModMap%iVarDst(FieldTransAcc), Mapping%MeshMap%dM%fx_p, dUdy)
      end if

      ! Translation displacement to Translation velocity
      if (allocated(Mapping%MeshMap%dM%tv_us)) then
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldTransDisp), VarsDst%u, ModMap%iVarDst(FieldTransVel), Mapping%MeshMap%dM%tv_us, dUdy)
      end if

      ! Translation displacement to Translation acceleration
      if (allocated(Mapping%MeshMap%dM%ta_us)) then
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldTransDisp), VarsDst%u, ModMap%iVarDst(FieldTransAcc), Mapping%MeshMap%dM%ta_us, dUdy)
      end if

      ! Angular velocity to Translation acceleration
      if (allocated(Mapping%MeshMap%dM%ta_rv)) then
         call SumBlock(VarsSrc%y, ModMap%iVarSrc(FieldAngularVel), VarsDst%u, ModMap%iVarDst(FieldTransAcc), Mapping%MeshMap%dM%ta_rv, dUdy)
      end if
   end subroutine

   subroutine SumBlock(VarArySrc, iVarSrc, VarAryDst, iVarDst, SrcM, DstM)
      type(ModVarType), intent(in)     :: VarArySrc(:), VarAryDst(:)
      integer(IntKi), intent(in)       :: iVarSrc, iVarDst
      real(R8Ki), intent(in)           :: SrcM(:, :)
      real(R8Ki), intent(inout)        :: DstM(:, :)

      ! If no variable index for source or destination, return
      if (iVarDst == 0 .or. iVarSrc == 0) return

      ! Get pointers to source and destination locations
      associate (iGluSrc => VarArySrc(iVarSrc)%iGlu, iGluDst => VarAryDst(iVarDst)%iGlu)

         ! Subtracts the source matrix from the destination sub-matrix
         associate (DstSubM => DstM(iGluDst(1):iGluDst(2), iGluSrc(1):iGluSrc(2)))
            DstSubM = DstSubM - SrcM
         end associate

      end associate
   end subroutine

   logical function Failed()
      Failed = ErrStat2 >= AbortErrLev
      if (Failed) call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
   end function
end subroutine


subroutine VarUnpackInput(ModData, Var, ValAry, T, iInput, ErrStat, ErrMsg)
   type(ModDataType), intent(in)          :: ModData
   type(ModVarType), intent(in)           :: Var
   real(R8Ki), intent(in)                 :: ValAry(:)
   type(FAST_TurbineType), intent(inout)  :: T           !< Turbine data
   integer(IntKi), intent(in)             :: iInput
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg
   ErrStat = ErrID_None
   ErrMsg = ''
   select case (ModData%ID)
   case (Module_AD)
      call AD_VarUnpackInput(Var, ValAry, T%AD%Input(iInput)%rotors(ModData%Ins))
   case (Module_ADsk)
      call ADsk_VarUnpackInput(Var, ValAry, T%ADsk%Input(iInput))
   case (Module_BD)
      call BD_VarUnpackInput(Var, ValAry, T%BD%Input(iInput, ModData%Ins))
   case (Module_ED)
      call ED_VarUnpackInput(Var, ValAry, T%ED%Input(iInput, ModData%Ins))
   case (Module_SED)
      call SED_VarUnpackInput(Var, ValAry, T%SED%Input(iInput))
   case (Module_RD)
      call RD_VarUnpackInput(Var, ValAry, T%RD%Input(iInput))
   case (Module_ExtLd)
      call ExtLd_VarUnpackInput(Var, ValAry, T%ExtLd%u)
   case (Module_ExtInfw)
      call ExtInfw_VarUnpackInput(Var, ValAry, T%ExtInfw%u)
   case (Module_ExtPtfm)
      call ExtPtfm_VarUnpackInput(Var, ValAry, T%ExtPtfm%Input(iInput, ModData%Ins))
   case (Module_FEAM)
      call FEAM_VarUnpackInput(Var, ValAry, T%FEAM%Input(iInput))
   case (Module_HD)
      call HydroDyn_VarUnpackInput(Var, ValAry, T%HD%Input(iInput, ModData%Ins))
   case (Module_IceD)
      call IceD_VarUnpackInput(Var, ValAry, T%IceD%Input(iInput, ModData%Ins))
   case (Module_IceF)
      call IceFloe_VarUnpackInput(Var, ValAry, T%IceF%Input(iInput))
   case (Module_IfW)
      call InflowWind_VarUnpackInput(Var, ValAry, T%IfW%Input(iInput))
   case (Module_MAP)
      call MAP_VarUnpackInput(Var, ValAry, T%MAP%Input(iInput))
   case (Module_MD)
      call MD_VarUnpackInput(Var, ValAry, T%MD%Input(iInput))
   case (Module_Orca)
      call Orca_VarUnpackInput(Var, ValAry, T%Orca%Input(iInput))
   case (Module_SD)
      call SD_VarUnpackInput(Var, ValAry, T%SD%Input(iInput, ModData%Ins))
   case (Module_SeaSt)
      call SeaSt_VarUnpackInput(Var, ValAry, T%SeaSt%Input(iInput))
   case (Module_SrvD)
      call SrvD_VarUnpackInput(Var, ValAry, T%SrvD%Input(iInput,ModData%Ins))
   case default
      call SetErrStat(ErrID_Fatal, "Unsupported module: "//ModData%Abbr, ErrStat, ErrMsg, "VarPackInput")
   end select
end subroutine


subroutine VarPackOutput(ModData, Var, ValAry, T, ErrStat, ErrMsg)
   type(ModDataType), intent(in)       :: ModData
   type(ModVarType), intent(in)        :: Var
   real(R8Ki), intent(inout)           :: ValAry(:)
   type(FAST_TurbineType), intent(in)  :: T           !< Turbine data
   integer(IntKi), intent(out)         :: ErrStat
   character(*), intent(out)           :: ErrMsg
   ErrStat = ErrID_None
   ErrMsg = ''
   select case (ModData%ID)
   case (Module_AD)
      call AD_VarPackOutput(Var, T%AD%y%rotors(ModData%Ins), ValAry)
   case (Module_ADsk)
      call ADsk_VarPackOutput(Var, T%ADsk%y, ValAry)
   case (Module_BD)
      call BD_VarPackOutput(Var, T%BD%y(ModData%Ins), ValAry)
   case (Module_ED)
      call ED_VarPackOutput(Var, T%ED%y(ModData%Ins), ValAry)
   case (Module_SED)
      call SED_VarPackOutput(Var, T%SED%y, ValAry)
   case (Module_RD)
      call RD_VarPackOutput(Var, T%RD%y, ValAry)
   case (Module_ExtLd)
      call ExtLd_VarPackOutput(Var, T%ExtLd%y, ValAry)
   case (Module_ExtInfw)
      call ExtInfw_VarPackOutput(Var, T%ExtInfw%y, ValAry)
   case (Module_ExtPtfm)
      call ExtPtfm_VarPackOutput(Var, T%ExtPtfm%y(ModData%Ins), ValAry)
   case (Module_FEAM)
      call FEAM_VarPackOutput(Var, T%FEAM%y, ValAry)
   case (Module_HD)
      call HydroDyn_VarPackOutput(Var, T%HD%y(ModData%Ins), ValAry)
   case (Module_IceD)
      call IceD_VarPackOutput(Var, T%IceD%y(ModData%Ins), ValAry)
   case (Module_IceF)
      call IceFloe_VarPackOutput(Var, T%IceF%y, ValAry)
   case (Module_IfW)
      call InflowWind_VarPackOutput(Var, T%IfW%y, ValAry)
   case (Module_MAP)
      call MAP_VarPackOutput(Var, T%MAP%y, ValAry)
   case (Module_MD)
      call MD_VarPackOutput(Var, T%MD%y, ValAry)
   case (Module_Orca)
      call Orca_VarPackOutput(Var, T%Orca%y, ValAry)
   case (Module_SD)
      call SD_VarPackOutput(Var, T%SD%y(ModData%Ins), ValAry)
   case (Module_SeaSt)
      call SeaSt_VarPackOutput(Var, T%SeaSt%y, ValAry)
   case (Module_SrvD)
      call SrvD_VarPackOutput(Var, T%SrvD%y(ModData%Ins), ValAry)
   case default
      call SetErrStat(ErrID_Fatal, "Unsupported module: "//ModData%Abbr, ErrStat, ErrMsg, "VarPackOutput")
   end select
end subroutine


subroutine FAST_InputSolve(iModDst, ModAry, MapAry, iInput, Turbine, ErrStat, ErrMsg, VarMapAry)
   integer(IntKi), intent(in)                      :: iModDst     !< Destination module index in module data array
   type(ModDataType), intent(in)                   :: ModAry(:)   !< Module data
   type(MappingType), intent(inout)                :: MapAry(:)   !< Mesh and variable mappings
   integer(IntKi), intent(in)                      :: iInput      !< Input index to store data
   type(FAST_TurbineType), target, intent(inout)   :: Turbine     !< Turbine type
   integer(IntKi), intent(out)                     :: ErrStat
   character(*), intent(out)                       :: ErrMsg
   type(VarMapType), optional, intent(in)          :: VarMapAry(:)

   character(*), parameter                         :: RoutineName = 'FAST_InputSolve'
   integer(IntKi)                                  :: ErrStat2
   character(ErrMsgLen)                            :: ErrMsg2

   integer(IntKi)                                  :: i

   ErrStat = ErrID_None
   ErrMsg = ''

   if (present(VarMapAry)) then

      ! Loop through mappings and zero load meshes before transfer
      do i = 1, size(VarMapAry)
         associate (Mapping => MapAry(VarMapAry(i)%iMapping))

            ! Skip mappings where this isn't the destination module
            if (iModDst /= Mapping%iModDst) cycle

            ! Skip mappings that are not ready
            if (.not. Mapping%Ready) cycle

            ! Switch based on mapping type
            select case (Mapping%MapType)

            ! If this is a load mesh mapping, clear the loads
            case (Map_LoadMesh)
               call ZeroDstLoadMesh(Mapping, ModAry(Mapping%iModDst))
            
            ! If this is a custom mesh mapping and a destination mesh is specified, clear the loads
            case (Map_Custom)
               if (Mapping%DstDL%Num /= 0) call ZeroDstLoadMesh(Mapping, ModAry(Mapping%iModDst))

            end select
            
         end associate
      end do

      ! Loop through mappings and perform input solve
      do i = 1, size(VarMapAry)
         associate (Mapping => MapAry(VarMapAry(i)%iMapping))

            ! Skip mappings where this isn't the destination module
            if (iModDst /= VarMapAry(i)%iModDst) cycle

            ! Skip mappings that are not ready
            if (.not. Mapping%Ready) cycle

            ! Perform input solve
            call InputSolveMapping(MapAry(VarMapAry(i)%iMapping), ModAry(VarMapAry(i)%iModSrc), ModAry(VarMapAry(i)%iModDst))
            if (ErrStat >= AbortErrLev) return
         end associate
      end do
   
   else

      ! Loop through mappings and zero load meshes before transfer
      do i = 1, size(MapAry)

         ! Skip mappings that are not ready
         if (.not. MapAry(i)%Ready) cycle

         ! Skip mappings where this isn't the destination module
         if (iModDst /= MapAry(i)%iModDst) cycle

         ! Switch based on mapping type
         select case (MapAry(i)%MapType)

         ! If this is a load mesh mapping, clear the loads
         case (Map_LoadMesh)
            call ZeroDstLoadMesh(MapAry(i), ModAry(MapAry(i)%iModDst))
         
         ! If this is a custom mesh mapping and a destination mesh is specified, clear the loads
         case (Map_Custom)
            if (MapAry(i)%DstDL%Num /= 0) call ZeroDstLoadMesh(MapAry(i), ModAry(MapAry(i)%iModDst))

         end select
      end do

      ! Loop through mappings and perform input solve
      do i = 1, size(MapAry)

         ! Skip mappings where this isn't the destination module
         if (iModDst /= MapAry(i)%iModDst) cycle

         ! Skip mappings that are not ready
         if (.not. MapAry(i)%Ready) cycle

         ! Perform input solve
         call InputSolveMapping(MapAry(i), ModAry(MapAry(i)%iModSrc), ModAry(MapAry(i)%iModDst))
         if (ErrStat >= AbortErrLev) return
      end do
   end if

contains

   subroutine ZeroDstLoadMesh(Mapping, ModDst)
      type(MappingType), intent(inout) :: Mapping
      type(ModDataType), intent(in)    :: ModDst
      type(MeshType), pointer          :: DstMesh

      ! Get pointer to destination load mesh
      call FAST_InputMeshPointer(ModDst, Turbine, Mapping%DstDL, DstMesh, iInput, ErrStat2, ErrMsg2)
      if (Failed()) return

      ! If mesh has force, set it to zero
      if (DstMesh%fieldmask(MASKID_FORCE)) DstMesh%Force = 0.0_ReKi

      ! If mesh has moment, set it to zero
      if (DstMesh%fieldmask(MASKID_MOMENT)) DstMesh%Moment = 0.0_ReKi

   end subroutine

   subroutine InputSolveMapping(Mapping, ModSrc, ModDst)
      type(MappingType), intent(inout) :: Mapping
      type(ModDataType), intent(in)    :: ModSrc, ModDst
      type(MeshType), pointer          :: SrcMesh, DstMesh
      type(MeshType), pointer          :: SrcDispMesh, DstDispMesh

      ! Select based on type of mapping
      select case (Mapping%MapType)

      case (Map_Custom)

         call Custom_InputSolve(Mapping, ModSrc, ModDst, iInput, Turbine, ErrStat2, ErrMsg2)
         if (Failed()) return

      case (Map_Variable)

         ! Pack module output value into array
         call VarPackOutput(ModSrc, Mapping%SrcVar, Mapping%VarData, Turbine, ErrStat2, ErrMsg2)
         if (Failed()) return

         ! If fewer source values than destination values, copy first value to all values
         if (Mapping%SrcVar%Num < Mapping%DstVar%Num) then
            Mapping%VarData = Mapping%VarData(1)
         end if

         ! Unpack array into module input
         call VarUnpackInput(ModDst, Mapping%DstVar, Mapping%VarData, Turbine, iInput, ErrStat2, ErrMsg2)
         if (Failed()) return

      case (Map_MotionMesh)

         ! Get source and destination meshes
         call FAST_OutputMeshPointer(ModSrc, Turbine, Mapping%SrcDL, SrcMesh, ErrStat2, ErrMsg2)
         if (Failed()) return
         call FAST_InputMeshPointer(ModDst, Turbine, Mapping%DstDL, DstMesh, iInput, ErrStat2, ErrMsg2)
         if (Failed()) return

         ! Perform transfer based on type
         call TransferMesh(Mapping%XfrType, SrcMesh, DstMesh, Mapping%MeshMap, ErrStat=ErrStat2, ErrMsg=ErrMsg2)
         if (Failed()) return

      case (Map_LoadMesh)

         ! Get source and destination meshes
         call FAST_OutputMeshPointer(ModSrc, Turbine, Mapping%SrcDL, SrcMesh, ErrStat2, ErrMsg2)
         if (Failed()) return
         call FAST_InputMeshPointer(ModDst, Turbine, Mapping%DstDL, DstMesh, iInput, ErrStat2, ErrMsg2)
         if (Failed()) return

         ! Get source and destination displacement meshes
         ! Note: Displacement meshes always references current input index when in input
         call FAST_InputMeshPointer(ModSrc, Turbine, Mapping%SrcDispDL, SrcDispMesh, INPUT_CURR, ErrStat2, ErrMsg2)
         if (Failed()) return
         call FAST_OutputMeshPointer(ModDst, Turbine, Mapping%DstDispDL, DstDispMesh, ErrStat2, ErrMsg2)
         if (ErrStat2 == ErrID_Fatal) call FAST_InputMeshPointer(ModDst, Turbine, Mapping%DstDispDL, DstDispMesh, INPUT_CURR, ErrStat2, ErrMsg2)
         if (Failed()) return

         ! If DstDispMesh is a sibling of DstMesh
         if (Mapping%DstUsesSibling) then

            ! Transfer the load mesh to the temporary load mesh to be summed below
            call TransferMesh(Mapping%XfrType, SrcMesh, Mapping%TmpLoadMesh, Mapping%MeshMap, SrcDispMesh, DstDispMesh, ErrStat2, ErrMsg2)
            if (Failed()) return

         else

            ! Transfer destination displacement mesh to temporary motion mesh (cousin of destination load mesh)
            call TransferMesh(Mapping%XfrTypeAux, DstDispMesh, Mapping%TmpMotionMesh, Mapping%MeshMapAux, ErrStat=ErrStat2, ErrMsg=ErrMsg2)
            if (Failed()) return
            
            ! Transfer to temporary load mesh using the temporary motion mesh as the destination displacement mesh
            call TransferMesh(Mapping%XfrType, SrcMesh, Mapping%TmpLoadMesh, Mapping%MeshMap, SrcDispMesh, Mapping%TmpMotionMesh, ErrStat2, ErrMsg2)
            if (Failed()) return

         end if

         ! Sum loads from temporary mesh to destination mesh
         if (DstMesh%fieldmask(MASKID_FORCE)) DstMesh%Force = DstMesh%Force + Mapping%TmpLoadMesh%Force
         if (DstMesh%fieldmask(MASKID_MOMENT)) DstMesh%Moment = DstMesh%Moment + Mapping%TmpLoadMesh%Moment

      end select

   end subroutine

   logical function Failed()
      Failed = ErrStat2 /= ErrID_None
      if (Failed) call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, &
                                  RoutineName//':Module='//trim(ModAry(iModDst)%Abbr)// &
                                  ', Instance='//Num2LStr(ModAry(iModDst)%Ins))
   end function
end subroutine


! Reset mapping read flags
subroutine FAST_ResetMappingReady(MapAry)
   type(MappingType), intent(inout) :: MapAry(:)   !< Mesh and variable mappings
   integer(IntKi)                   :: i
   do i = 1, size(MapAry)
      select case (MapAry(i)%SrcModID)
      case (Module_ExtInfw)   ! Modules always ready to transfer
         MapAry(i)%Ready = .true.
      case default            ! Default to transfer is not ready
         MapAry(i)%Ready = .false.
      end select
   end do
end subroutine


! TransferMesh calls the specific transfer function based on
! transfer type (Point_to_Point, Point_to_Line2, etc.)
subroutine TransferMesh(Typ, Src, Dst, MeshMap, SrcDisp, DstDisp, ErrStat, ErrMsg)
   integer(IntKi), intent(in)             :: Typ
   type(MeshType), intent(in)             :: Src
   type(MeshType), intent(inout)          :: Dst
   type(MeshMapType), intent(inout)       :: MeshMap
   type(MeshType), optional, intent(in)   :: SrcDisp, DstDisp
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg
   select case (Typ)
   case (Xfr_Point_to_Point)
      call Transfer_Point_to_Point(Src, Dst, MeshMap, ErrStat, ErrMsg, SrcDisp, DstDisp)
   case (Xfr_Point_to_Line2)
      call Transfer_Point_to_Line2(Src, Dst, MeshMap, ErrStat, ErrMsg, SrcDisp, DstDisp)
   case (Xfr_Line2_to_Point)
      call Transfer_Line2_to_Point(Src, Dst, MeshMap, ErrStat, ErrMsg, SrcDisp, DstDisp)
   case (Xfr_Line2_to_Line2)
      call Transfer_Line2_to_Line2(Src, Dst, MeshMap, ErrStat, ErrMsg, SrcDisp, DstDisp)
   case default
      ErrStat = ErrID_Fatal
      ErrMsg = "TransferMesh: unknown transfer type: "//Num2LStr(Typ)
   end select
end subroutine


subroutine Custom_InputSolve(Mapping, ModSrc, ModDst, iInput, T, ErrStat, ErrMsg)
   type(MappingType), intent(inout)       :: Mapping
   type(ModDataType), intent(in)          :: ModSrc, ModDst
   integer(IntKi), intent(in)             :: iInput
   type(FAST_TurbineType), intent(inout)  :: T           !< Turbine type
   integer(IntKi), intent(out)            :: ErrStat
   character(*), intent(out)              :: ErrMsg

   character(*), parameter                :: RoutineName = 'Custom_InputSolve'
   integer(IntKi)                         :: ErrStat2
   character(ErrMsgLen)                   :: ErrMsg2
   integer(IntKi)                         :: i, j, k, iRot, iBld
   
   real(R8Ki)                             :: omega_c(3)
   real(R8Ki)                             :: r(3), r_hub(3)
   real(R8Ki)                             :: Vrot(3), Vel(3)
   real(R8Ki)                             :: DampingForce(3)
   real(ReKi)                             :: RotDir      !< +1 normal, -1 for a mirrored rotor
   
   ErrStat = ErrID_None
   ErrMsg = ''

   ! Select based on mapping description
   select case (Mapping%Desc)

!-------------------------------------------------------------------------------
! AeroDyn Inputs
!-------------------------------------------------------------------------------

   case (Custom_ExtInfw_to_AD)

      ! ExtInfw updates the flow field used by InflowWind and AeroDyn so consider that an
      ! input to InflowWind and perform the update during InflowWind's input solve
      call ExtInfw_UpdateFlowField(T%p_FAST, T%ExtInfw, ErrStat2, ErrMsg2)
      if (Failed()) return

   case (Custom_SrvD_to_AD)

      ! Set Control parameter (i.e. flaps) if using ServoDyn bem:
      ! This takes in flap deflection for each blade (only one flap deflection angle per blade),
      ! from ServoDyn (which comes from Bladed style DLL controller)
      ! Commanded Airfoil UserProp for blade (must be same units as given in AD15 airfoil tables)
      ! This is passed to AD15 to be interpolated with the airfoil table userprop column
      ! (might be used for airfoil flap angles for example)
      ! Must be same units as given in airfoil (no unit conversions handled in code)ß
      do i = 1, size(T%AD%Input(iInput)%rotors(ModDst%Ins)%UserProp, dim=2)   ! Blade
         T%AD%Input(iInput)%rotors(ModDst%Ins)%UserProp(:, i) = T%SrvD%y(ModSrc%Ins)%BlAirfoilCom(i)
      end do

!-------------------------------------------------------------------------------
! ADsk Inputs
!-------------------------------------------------------------------------------

   case (Custom_ED_to_ADsk)

      T%ADsk%Input(iInput)%RotSpeed   = T%ED%y(ModSrc%Ins)%RotSpeed
      T%ADsk%Input(iInput)%BlPitch    = T%ED%y(ModSrc%Ins)%BlPitch(1)   ! ADsk only uses collective blade pitch

   case (Custom_SED_to_ADsk)

      T%ADsk%Input(iInput)%RotSpeed   = T%SED%y%RotSpeed
      T%ADsk%Input(iInput)%BlPitch    = T%SED%y%BlPitch(1)   ! ADsk only uses collective blade pitch

!-------------------------------------------------------------------------------
! BeamDyn Inputs
!-------------------------------------------------------------------------------

   case (Custom_BD_Blade_Damping)

      ! Get rotational velocity and current hub position
      omega_c = T%ED%y(ModSrc%iRotor)%RotSpeed * T%ED%y(ModSrc%iRotor)%HubPtMotion%Orientation(1,:,1)
      r_hub   = T%ED%y(ModSrc%iRotor)%HubPtMotion%Position(:,1) + T%ED%y(ModSrc%iRotor)%HubPtMotion%TranslationDisp(:,1)

      ! Get blade velocities at load mesh locations
      call TransferMesh(Mapping%XfrType, T%BD%y(Mapping%DstIns)%BldMotion, Mapping%TmpMotionMesh, Mapping%MeshMap, ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

      ! Remove rotor rotational velocity from node velocity
      do i = 1, Mapping%TmpMotionMesh%Nnodes
         r = Mapping%TmpMotionMesh%Position(:,i) +  Mapping%TmpMotionMesh%TranslationDisp(:,i) - r_hub
         Vrot = cross_product(omega_c, r)
         Mapping%TmpMotionMesh%TranslationVel(:,i) = Mapping%TmpMotionMesh%TranslationVel(:,i) - Vrot
      end do

      ! Apply damping force as Bld_Kdmp*(node velocity)
      T%BD%Input(iInput, Mapping%DstIns)%PointLoad%Force = T%BD%Input(iInput, Mapping%DstIns)%PointLoad%Force - T%p_FAST%Bld_Kdmp * Mapping%TmpMotionMesh%TranslationVel

!-------------------------------------------------------------------------------
! ElastoDyn Inputs
!-------------------------------------------------------------------------------

   case (Custom_SrvD_to_ED)

      ! MirrorRotor: ServoDyn works entirely in the clockwise convention, so signals
      ! crossing this boundary are converted rather than ServoDyn being told anything.
      ! GenTrq and HSSBrTrqC are not converted: ElastoDyn applies RotDir to the generator
      ! torque itself, and the brake torque is signed there by the rotation direction.
      ! Yaw is not converted either: it acts about the vertical axis in the inertial
      ! frame, so it is not a rotor-convention quantity. ServoDyn is given the physical
      ! yaw angle and rate through the ordinary variable mapping, which already makes
      ! its yaw spring and damper mirror correctly.
      RotDir = 1.0_ReKi
      if (T%p_FAST%MirrorRotor(ModDst%iRotor)) RotDir = -1.0_ReKi

      T%ED%Input(iInput, ModDst%Ins)%GenTrq = T%SrvD%y(ModSrc%Ins)%GenTrq
      T%ED%Input(iInput, ModDst%Ins)%HSSBrTrqC = T%SrvD%y(ModSrc%Ins)%HSSBrTrqC
      T%ED%Input(iInput, ModDst%Ins)%BlPitchCom = T%SrvD%y(ModSrc%Ins)%BlPitchCom
      T%ED%Input(iInput, ModDst%Ins)%BlPitchMom = RotDir*T%SrvD%y(ModSrc%Ins)%BlPitchMom
      T%ED%Input(iInput, ModDst%Ins)%YawMom = T%SrvD%y(ModSrc%Ins)%YawMom

   case (Custom_ED_Tower_Damping)

      ! Get tower velocities at load mesh locations
      call TransferMesh(Mapping%XfrType, T%ED%y(ModDst%Ins)%TowerLn2Mesh, Mapping%TmpMotionMesh, Mapping%MeshMap, ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

      ! Apply damping force as Twr_Kdmp*(node velocity)
      T%ED%Input(iInput, Mapping%DstIns)%TowerPtLoads%Force = T%ED%Input(iInput, Mapping%DstIns)%TowerPtLoads%Force - T%p_FAST%Twr_Kdmp * Mapping%TmpMotionMesh%TranslationVel

   case (Custom_ED_Blade_Damping)

      ! Get rotational velocity and current hub position
      omega_c = T%ED%y(ModDst%Ins)%RotSpeed * T%ED%y(ModDst%Ins)%HubPtMotion%Orientation(1,:,1)
      r_hub   = T%ED%y(ModDst%Ins)%HubPtMotion%Position(:,1) + T%ED%y(ModDst%Ins)%HubPtMotion%TranslationDisp(:,1)

      ! Get blade velocities at load mesh locations
      call TransferMesh(Mapping%XfrType, T%ED%y(ModDst%Ins)%BladeLn2Mesh(Mapping%i), Mapping%TmpMotionMesh, Mapping%MeshMap, ErrStat=ErrStat2, ErrMsg=ErrMsg2)
      if (Failed()) return

      ! Remove rotor rotational velocity from node velocity
      do i = 1, Mapping%TmpMotionMesh%Nnodes
         r = Mapping%TmpMotionMesh%Position(:,i) + Mapping%TmpMotionMesh%TranslationDisp(:,i) - r_hub
         Vrot = cross_product(omega_c, r)
         Mapping%TmpMotionMesh%TranslationVel(:,i) = Mapping%TmpMotionMesh%TranslationVel(:,i) - Vrot
      end do

      ! Apply damping force as Bld_Kdmp*(node velocity)
      T%ED%Input(iInput, Mapping%DstIns)%BladePtLoads(Mapping%i)%Force = T%ED%Input(iInput, Mapping%DstIns)%BladePtLoads(Mapping%i)%Force - T%p_FAST%Bld_Kdmp * Mapping%TmpMotionMesh%TranslationVel

   case (Custom_FF_to_ED)

      T%ED%Input(iInput, Mapping%DstIns)%PlatformPtMesh%Force  = T%ED%Input(iInput, Mapping%DstIns)%PlatformPtMesh%Force  + T%m_Glue%Ext%SubstructureLoadsFF%Force
      T%ED%Input(iInput, Mapping%DstIns)%PlatformPtMesh%Moment = T%ED%Input(iInput, Mapping%DstIns)%PlatformPtMesh%Moment + T%m_Glue%Ext%SubstructureLoadsFF%Moment

!-------------------------------------------------------------------------------
! SED Inputs
!-------------------------------------------------------------------------------

   case (Custom_SrvD_to_SED)

      T%SED%Input(iInput)%GenTrq = T%SrvD%y(ModSrc%Ins)%GenTrq
      T%SED%Input(iInput)%HSSBrTrqC = T%SrvD%y(ModSrc%Ins)%HSSBrTrqC
      T%SED%Input(iInput)%BlPitchCom = T%SrvD%y(ModSrc%Ins)%BlPitchCom
      T%SED%Input(iInput)%YawPosCom = T%SrvD%y(ModSrc%Ins)%YawPosCom
      T%SED%Input(iInput)%YawRateCom = T%SrvD%y(ModSrc%Ins)%YawRateCom

!-------------------------------------------------------------------------------
! ExtInfw Inputs
!-------------------------------------------------------------------------------

   case (Custom_AD_to_ExtInfw)

      call ExtInfw_SetInputs(T%p_FAST, T%AD%Input(iInput), T%AD%y, T%SrvD%y(ModDst%Ins), T%ExtInfw, ErrStat2, ErrMsg2)
      if (Failed()) return
      call ExtInfw_SetWriteOutput(T%ExtInfw)

!-------------------------------------------------------------------------------
! ExtLoads Inputs
!-------------------------------------------------------------------------------

   case (Custom_ED_to_ExtLd)

      T%ExtLd%u%az = T%ED%y(ModSrc%Ins)%LSSTipPxa
      T%ExtLd%u%DX_u%bldPitch(:) = T%ED%y(ModSrc%Ins)%BlPitch

      ! Note: this may be better inside CalcOutput
      call ExtLd_ConvertInpDataForExtProg(T%ExtLd%u, T%ExtLd%p, ErrStat2, ErrMsg2)
      CALL SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      if (ErrStat >= AbortErrLev) return

!-------------------------------------------------------------------------------
! InflowWind Inputs
!-------------------------------------------------------------------------------

   case (Custom_ED_to_IfW)

      ! This section should be refactored so that IfW uses a hub point mesh
      T%IfW%Input(iInput)%HubPosition = T%ED%y(ModSrc%Ins)%HubPtMotion%Position(:, 1) + &
                                        T%ED%y(ModSrc%Ins)%HubPtMotion%TranslationDisp(:, 1)
      T%IfW%Input(iInput)%HubOrientation = T%ED%y(ModSrc%Ins)%HubPtMotion%Orientation(:, :, 1)

      ! MHK: shift hub position from MSL frame to seabed frame for InflowWind
      if (T%p_FAST%MHK /= MHK_None) then
         T%IfW%Input(iInput)%HubPosition(3) = T%IfW%Input(iInput)%HubPosition(3) + T%p_FAST%WtrDpth
      end if

      ! Set Lidar position directly from hub motion mesh
      T%IfW%Input(iInput)%lidar%HubDisplacementX = T%ED%y(ModSrc%Ins)%HubPtMotion%TranslationDisp(1, 1)
      T%IfW%Input(iInput)%lidar%HubDisplacementY = T%ED%y(ModSrc%Ins)%HubPtMotion%TranslationDisp(2, 1)
      T%IfW%Input(iInput)%lidar%HubDisplacementZ = T%ED%y(ModSrc%Ins)%HubPtMotion%TranslationDisp(3, 1)

   case (Custom_SED_to_IfW)

      ! This section should be refactored so that IfW uses a hub point mesh
      T%IfW%Input(iInput)%HubPosition = T%SED%y%HubPtMotion%Position(:, 1) + &
                                        T%SED%y%HubPtMotion%TranslationDisp(:, 1)
      T%IfW%Input(iInput)%HubOrientation = T%SED%y%HubPtMotion%Orientation(:, :, 1)

      ! MHK: shift hub position from MSL frame to seabed frame for InflowWind
      if (T%p_FAST%MHK /= MHK_None) then
         T%IfW%Input(iInput)%HubPosition(3) = T%IfW%Input(iInput)%HubPosition(3) + T%p_FAST%WtrDpth
      end if

      ! Set Lidar position directly from hub motion mesh
      T%IfW%Input(iInput)%lidar%HubDisplacementX = T%SED%y%HubPtMotion%TranslationDisp(1, 1)
      T%IfW%Input(iInput)%lidar%HubDisplacementY = T%SED%y%HubPtMotion%TranslationDisp(2, 1)
      T%IfW%Input(iInput)%lidar%HubDisplacementZ = T%SED%y%HubPtMotion%TranslationDisp(3, 1)

   case (Custom_SrvD_to_IfW)

!-------------------------------------------------------------------------------
! MoorDyn Inputs
!-------------------------------------------------------------------------------

   case (Custom_SrvD_to_MD)

      ! Use Rotor 1 ServoDyn for MoorDyn inputs (free-form input format: the ServoDyn instance that names MoorDyn)
      if (FlexTopo_SrvDCableSrc(ModSrc, T%p_FAST%InputFormat)) then
         if (allocated(T%MD%Input(iInput)%DeltaL) .and. allocated(T%SrvD%y(ModSrc%Ins)%CableDeltaL)) then
            T%MD%Input(iInput)%DeltaL = T%SrvD%y(ModSrc%Ins)%CableDeltaL      ! these should be sized identically during init
         end if

         if (allocated(T%MD%Input(iInput)%DeltaLdot) .and. allocated(T%SrvD%y(ModSrc%Ins)%CableDeltaLdot)) then
            T%MD%Input(iInput)%DeltaLdot = T%SrvD%y(ModSrc%Ins)%CableDeltaLdot   ! these should be sized identically during init
         end if
      end if

!-------------------------------------------------------------------------------
! SubDyn Inputs
!-------------------------------------------------------------------------------

   case (Custom_SrvD_to_SD)

      ! Use Rotor 1 ServoDyn for SubDyn inputs (free-form input format: the ServoDyn instance that names this SubDyn instance)
      if (FlexTopo_SrvDCableSrc(ModSrc, T%p_FAST%InputFormat)) then
         if (allocated(T%SD%Input(iInput, ModDst%Ins)%CableDeltaL) .and. allocated(T%SrvD%y(ModSrc%Ins)%CableDeltaL)) then
            T%SD%Input(iInput, ModDst%Ins)%CableDeltaL = T%SrvD%y(ModSrc%Ins)%CableDeltaL   ! these should be sized identically during init
         end if
      end if

   case (Custom_FF_to_SD)

      T%SD%Input(iInput, ModDst%Ins)%LMesh%Force  = T%SD%Input(iInput, ModDst%Ins)%LMesh%Force  + T%m_Glue%Ext%SubstructureLoadsFF%Force
      T%SD%Input(iInput, ModDst%Ins)%LMesh%Moment = T%SD%Input(iInput, ModDst%Ins)%LMesh%Moment + T%m_Glue%Ext%SubstructureLoadsFF%Moment

!-------------------------------------------------------------------------------
! ServoDyn Inputs
!-------------------------------------------------------------------------------

   case (Custom_BD_to_SrvD)

      iBld = T%p_FAST%BDBldMap(ModSrc%Ins)

      ! MirrorRotor: BeamDyn's root moments are physical while BlPitch is presented in
      ! the clockwise convention, so the in-plane moment is converted to the clockwise
      ! convention first and the pitch rotation applied after. Flipping the rotated
      ! result instead would put the wrong sign on the sine terms of both components
      ! at nonzero pitch. (The ElastoDyn path below flips its already-rotated RootMxc
      ! because ElastoDyn pitches the mirrored blade physically, by the opposite angle.)
      RotDir = 1.0_ReKi
      if (T%p_FAST%MirrorRotor(ModDst%iRotor)) RotDir = -1.0_ReKi

      T%SrvD%Input(iInput,ModDst%Ins)%RootMxc(iBld) = &
         RotDir*T%BD%y(Mapping%SrcIns)%RootMxr*cos(T%ED%y(ModDst%iRotor)%BlPitch(iBld)) + &
         T%BD%y(Mapping%SrcIns)%RootMyr*sin(T%ED%y(ModDst%iRotor)%BlPitch(iBld))

      T%SrvD%Input(iInput,ModDst%Ins)%RootMyc(iBld) = &
         -RotDir*T%BD%y(Mapping%SrcIns)%RootMxr*sin(T%ED%y(ModDst%iRotor)%BlPitch(iBld)) + &
         T%BD%y(Mapping%SrcIns)%RootMyr*cos(T%ED%y(ModDst%iRotor)%BlPitch(iBld))

   case (Custom_ED_to_SrvD)

      ! MirrorRotor: everything ServoDyn sees is presented in the clockwise convention, so
      ! an unmodified controller behaves exactly as it does on a clockwise rotor.
      ! In-plane and about-axis quantities flip; out-of-plane ones do not. HSS_Spd and
      ! BlPitch already arrive in that convention from ElastoDyn, and RotPwr is a product
      ! of two flipped quantities, so none of those are converted here.
      RotDir = 1.0_ReKi
      if (T%p_FAST%MirrorRotor(ModSrc%iRotor)) RotDir = -1.0_ReKi

      ! Blade root moment if this ElastoDyn instance models its blades (BeamDyn blades send theirs)
      if (.not. T%ED%p(ModSrc%Ins)%BD4Blades) then
         T%SrvD%Input(iInput,ModDst%Ins)%RootMxc = RotDir*T%ED%y(ModSrc%Ins)%RootMxc ! fixed-size arrays: always size 3
         T%SrvD%Input(iInput,ModDst%Ins)%RootMyc = T%ED%y(ModSrc%Ins)%RootMyc ! fixed-size arrays: always size 3
      end if

      ! Yaw is left alone: it is an inertial-frame quantity, so the yaw error stays
      ! physically correct and an unmodified yaw controller still points the nacelle
      ! into the real wind.
      T%SrvD%Input(iInput,ModDst%Ins)%YawAngle = T%ED%y(ModSrc%Ins)%YawAngle ! nacelle yaw plus platform yaw
      T%SrvD%Input(iInput,ModDst%Ins)%YawErr = T%SrvD%Input(iInput,ModDst%Ins)%WindDir - T%SrvD%Input(iInput,ModDst%Ins)%YawAngle ! the nacelle yaw error estimate (positive about zi-axis)

      T%SrvD%Input(iInput,ModDst%Ins)%BlPitch = T%ED%y(ModSrc%Ins)%BlPitch
      T%SrvD%Input(iInput,ModDst%Ins)%LSS_Spd = RotDir*T%ED%y(ModSrc%Ins)%LSS_Spd
      T%SrvD%Input(iInput,ModDst%Ins)%RotSpeed = RotDir*T%ED%y(ModSrc%Ins)%RotSpeed

      T%SrvD%Input(iInput,ModDst%Ins)%YawBrTAxp = T%ED%y(ModSrc%Ins)%YawBrTAxp
      T%SrvD%Input(iInput,ModDst%Ins)%YawBrTAyp = RotDir*T%ED%y(ModSrc%Ins)%YawBrTAyp
      T%SrvD%Input(iInput,ModDst%Ins)%LSSTipPxa = T%ED%y(ModSrc%Ins)%LSSTipPxa
      if (T%p_FAST%MirrorRotor(ModSrc%iRotor)) then
         ! Present a clockwise-increasing azimuth, re-wrapped into [0, 2pi).
         T%SrvD%Input(iInput,ModDst%Ins)%LSSTipPxa = -T%SrvD%Input(iInput,ModDst%Ins)%LSSTipPxa
         call Zero2TwoPi(T%SrvD%Input(iInput,ModDst%Ins)%LSSTipPxa)
      end if

      T%SrvD%Input(iInput,ModDst%Ins)%LSSTipMxa = RotDir*T%ED%y(ModSrc%Ins)%LSSTipMxa
      T%SrvD%Input(iInput,ModDst%Ins)%LSSTipMya = T%ED%y(ModSrc%Ins)%LSSTipMya
      T%SrvD%Input(iInput,ModDst%Ins)%LSSTipMza = RotDir*T%ED%y(ModSrc%Ins)%LSSTipMza
      T%SrvD%Input(iInput,ModDst%Ins)%LSSTipMys = T%ED%y(ModSrc%Ins)%LSSTipMys
      T%SrvD%Input(iInput,ModDst%Ins)%LSSTipMzs = RotDir*T%ED%y(ModSrc%Ins)%LSSTipMzs

      T%SrvD%Input(iInput,ModDst%Ins)%YawBrMyn = T%ED%y(ModSrc%Ins)%YawBrMyn
      T%SrvD%Input(iInput,ModDst%Ins)%YawBrMzn = RotDir*T%ED%y(ModSrc%Ins)%YawBrMzn
      T%SrvD%Input(iInput,ModDst%Ins)%NcIMURAxs = RotDir*T%ED%y(ModSrc%Ins)%NcIMURAxs
      T%SrvD%Input(iInput,ModDst%Ins)%NcIMURAys = T%ED%y(ModSrc%Ins)%NcIMURAys
      T%SrvD%Input(iInput,ModDst%Ins)%NcIMURAzs = RotDir*T%ED%y(ModSrc%Ins)%NcIMURAzs

      T%SrvD%Input(iInput,ModDst%Ins)%RotPwr = T%ED%y(ModSrc%Ins)%RotPwr

      T%SrvD%Input(iInput,ModDst%Ins)%LSShftFxa = T%ED%y(ModSrc%Ins)%LSShftFxa
      T%SrvD%Input(iInput,ModDst%Ins)%LSShftFys = RotDir*T%ED%y(ModSrc%Ins)%LSShftFys
      T%SrvD%Input(iInput,ModDst%Ins)%LSShftFzs = T%ED%y(ModSrc%Ins)%LSShftFzs

   case (Custom_SED_to_SrvD)

      ! MirrorRotor: as for ElastoDyn, ServoDyn is handed the clockwise convention.
      RotDir = 1.0_ReKi
      if (T%p_FAST%MirrorRotor(ModDst%iRotor)) RotDir = -1.0_ReKi

      ! ServoDyn inputs from combination of InflowWind and ElastoDyn
      T%SrvD%Input(iInput,ModDst%Ins)%YawAngle  = T%SED%y%Yaw     !nacelle yaw (platform rigid)
      T%SrvD%Input(iInput,ModDst%Ins)%YawErr    = T%SrvD%Input(iInput,ModDst%Ins)%WindDir - T%SrvD%Input(iInput,ModDst%Ins)%YawAngle ! the nacelle yaw error estimate (positive about zi-axis)

      ! ServoDyn inputs from Simplified-ElastoDyn
      T%SrvD%Input(iInput,ModDst%Ins)%Yaw       = T%SED%y%Yaw  !nacelle yaw
      T%SrvD%Input(iInput,ModDst%Ins)%YawRate   = T%SED%y%YawRate
      T%SrvD%Input(iInput,ModDst%Ins)%LSS_Spd   = RotDir*T%SED%y%RotSpeed
      T%SrvD%Input(iInput,ModDst%Ins)%HSS_Spd   = T%SED%y%HSS_Spd
      T%SrvD%Input(iInput,ModDst%Ins)%RotSpeed  = RotDir*T%SED%y%RotSpeed
      T%SrvD%Input(iInput,ModDst%Ins)%BlPitch   = T%SED%y%BlPitch

      ! root moments
      T%SrvD%Input(iInput,ModDst%Ins)%RootMxc = 0.0_ReKi         ! y_ED%RootMxc ! fixed-size arrays: always size 3
      T%SrvD%Input(iInput,ModDst%Ins)%RootMyc = 0.0_ReKi         ! y_ED%RootMyc ! fixed-size arrays: always size 3

      T%SrvD%Input(iInput,ModDst%Ins)%YawBrTAxp = 0.0_ReKi       ! y_ED%YawBrTAxp
      T%SrvD%Input(iInput,ModDst%Ins)%YawBrTAyp = 0.0_ReKi       ! y_ED%YawBrTAyp
      T%SrvD%Input(iInput,ModDst%Ins)%LSSTipPxa = T%SED%y%LSSTipPxa

      T%SrvD%Input(iInput,ModDst%Ins)%LSSTipMxa = T%SED%y%RotTrq
      T%SrvD%Input(iInput,ModDst%Ins)%LSSTipMya = 0.0_ReKi       !  y_ED%LSSTipMya
      T%SrvD%Input(iInput,ModDst%Ins)%LSSTipMza = 0.0_ReKi       !  y_ED%LSSTipMza
      T%SrvD%Input(iInput,ModDst%Ins)%LSSTipMys = 0.0_ReKi       !  y_ED%LSSTipMys
      T%SrvD%Input(iInput,ModDst%Ins)%LSSTipMzs = 0.0_ReKi       !  y_ED%LSSTipMzs

      T%SrvD%Input(iInput,ModDst%Ins)%YawBrMyn  = 0.0_ReKi       !  y_ED%YawBrMyn
      T%SrvD%Input(iInput,ModDst%Ins)%YawBrMzn  = 0.0_ReKi       !  y_ED%YawBrMzn
      T%SrvD%Input(iInput,ModDst%Ins)%NcIMURAxs = 0.0_ReKi       !  y_ED%NcIMURAxs
      T%SrvD%Input(iInput,ModDst%Ins)%NcIMURAys = 0.0_ReKi       !  y_ED%NcIMURAys
      T%SrvD%Input(iInput,ModDst%Ins)%NcIMURAzs = 0.0_ReKi       !  y_ED%NcIMURAzs

      T%SrvD%Input(iInput,ModDst%Ins)%RotPwr    = T%SED%y%RotPwr

      T%SrvD%Input(iInput,ModDst%Ins)%LSShftFxa = 0.0_ReKi       !  y_ED%LSShftFxa
      T%SrvD%Input(iInput,ModDst%Ins)%LSShftFys = 0.0_ReKi       !  y_ED%LSShftFys
      T%SrvD%Input(iInput,ModDst%Ins)%LSShftFzs = 0.0_ReKi       !  y_ED%LSShftFzs

   case (Custom_IfW_to_SrvD)

      T%SrvD%Input(iInput,ModDst%Ins)%WindDir = atan2(T%IfW%y%HubVel(2), T%IfW%y%HubVel(1))
      T%SrvD%Input(iInput,ModDst%Ins)%HorWindV = sqrt(T%IfW%y%HubVel(1)**2 + T%IfW%y%HubVel(2)**2)
      if (allocated(T%IfW%y%lidar%LidSpeed)) T%SrvD%Input(iInput,ModDst%Ins)%LidSpeed = T%IfW%y%lidar%LidSpeed
      if (allocated(T%IfW%y%lidar%MsrPositionsX)) T%SrvD%Input(iInput,ModDst%Ins)%MsrPositionsX = T%IfW%y%lidar%MsrPositionsX
      if (allocated(T%IfW%y%lidar%MsrPositionsY)) T%SrvD%Input(iInput,ModDst%Ins)%MsrPositionsY = T%IfW%y%lidar%MsrPositionsY
      if (allocated(T%IfW%y%lidar%MsrPositionsZ)) T%SrvD%Input(iInput,ModDst%Ins)%MsrPositionsZ = T%IfW%y%lidar%MsrPositionsZ
      T%SrvD%Input(iInput,ModDst%Ins)%YawErr = T%SrvD%Input(iInput,ModDst%Ins)%WindDir - T%SrvD%Input(iInput,ModDst%Ins)%YawAngle ! the nacelle yaw error estimate (positive about zi-axis)

   case (Custom_ExtInfw_to_SrvD)

      T%SrvD%Input(iInput,ModDst%Ins)%WindDir = ATAN2(T%ExtInfw%y%v(1), T%ExtInfw%y%u(1))
      T%SrvD%Input(iInput,ModDst%Ins)%HorWindV = SQRT(T%ExtInfw%y%u(1)**2 + T%ExtInfw%y%v(1)**2)
      if (allocated(T%SrvD%Input(iInput,ModDst%Ins)%LidSpeed)) T%SrvD%Input(iInput,ModDst%Ins)%LidSpeed = 0.0
      if (allocated(T%SrvD%Input(iInput,ModDst%Ins)%MsrPositionsX)) T%SrvD%Input(iInput,ModDst%Ins)%MsrPositionsX = 0.0
      if (allocated(T%SrvD%Input(iInput,ModDst%Ins)%MsrPositionsY)) T%SrvD%Input(iInput,ModDst%Ins)%MsrPositionsY = 0.0
      if (allocated(T%SrvD%Input(iInput,ModDst%Ins)%MsrPositionsz)) T%SrvD%Input(iInput,ModDst%Ins)%MsrPositionsz = 0.0
      
      ! the nacelle yaw error estimate (positive about zi-axis)
      T%SrvD%Input(iInput,ModDst%Ins)%YawErr = T%SrvD%Input(iInput,ModDst%Ins)%WindDir - T%SrvD%Input(iInput,ModDst%Ins)%YawAngle 

!-------------------------------------------------------------------------------
! Unknown Mapping
!-------------------------------------------------------------------------------

   case default

      ErrStat = ErrID_Fatal
      ErrMsg = "Custom_InputSolve: unknown mapping '"//trim(Mapping%Desc)//"'"

   end select

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine


subroutine FAST_ResetRemapFlags(Mods, Maps, T, ErrStat, ErrMsg)
   type(ModDataType), intent(in)                   :: Mods(:) !< Module data
   type(MappingType), intent(inout)                :: Maps(:)
   type(FAST_TurbineType), target, intent(inout)   :: T       !< Turbine type
   integer(IntKi), intent(out)                     :: ErrStat
   character(*), intent(out)                       :: ErrMsg

   character(*), parameter    :: RoutineName = 'FAST_ResetRemapFlags'
   integer(IntKi)             :: ErrStat2
   character(ErrMsgLen)       :: ErrMsg2
   integer(IntKi)             :: i, k
   type(MeshType), pointer    :: SrcMesh, DstMesh

   ErrStat = ErrID_None
   ErrMsg = ''

   ! Reset remap flags in mapping meshes
   do i = 1, size(Maps)
      select case (Maps(i)%MapType)
      case (Map_LoadMesh, Map_MotionMesh)

         if (associated(Maps(i)%TmpLoadMesh%RemapFlag)) Maps(i)%TmpLoadMesh%RemapFlag = .false.
         if (associated(Maps(i)%TmpMotionMesh%RemapFlag)) Maps(i)%TmpMotionMesh%RemapFlag = .false.

         call FAST_OutputMeshPointer(Mods(Maps(i)%iModSrc), T, Maps(i)%SrcDL, SrcMesh, ErrStat2, ErrMsg2)
         if (Failed()) return
         SrcMesh%RemapFlag = .false.

         call FAST_InputMeshPointer(Mods(Maps(i)%iModDst), T, Maps(i)%DstDL, DstMesh, INPUT_CURR, ErrStat2, ErrMsg2)
         if (Failed()) return
         DstMesh%RemapFlag = .false.

      end select
   end do

contains
   logical function Failed()
      call SetErrStat(ErrStat2, ErrMsg2, ErrStat, ErrMsg, RoutineName)
      Failed = ErrStat >= AbortErrLev
   end function
end subroutine

end module
