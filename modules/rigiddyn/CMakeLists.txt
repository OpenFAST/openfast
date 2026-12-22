#
# Copyright 2026 National Laboratory of the Rockies
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#

if (GENERATE_TYPES)
  generate_f90_types(src/RigidDyn_Registry.txt ${CMAKE_CURRENT_LIST_DIR}/src/RigidDyn_Types.f90)
endif()

add_library(rigiddynlib
  src/RigidDyn_Types.f90
  src/RigidDyn_Kin.f90
  src/RigidDyn_Solve.f90
  src/RigidDyn_IO.f90
  src/RigidDyn.f90
)
target_link_libraries(rigiddynlib nwtclibs)

add_executable(rigiddyn_driver
  src/driver/RigidDyn_Driver.f90
)
target_link_libraries(rigiddyn_driver rigiddynlib versioninfolib ${CMAKE_DL_LIBS})

install(TARGETS rigiddynlib rigiddyn_driver
  EXPORT "${CMAKE_PROJECT_NAME}Libraries"
  RUNTIME DESTINATION bin
  LIBRARY DESTINATION lib
  ARCHIVE DESTINATION lib
)
