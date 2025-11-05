cmake_minimum_required(VERSION 3.15)
project(MyProject LANGUAGES CXX)

# Build type & C++ standard
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Dependencies
find_package(CGAL REQUIRED)                      # -> CGAL::CGAL
find_package(Eigen3 3.4 REQUIRED NO_MODULE)      # -> Eigen3::Eigen
find_package(Threads REQUIRED)                   # -> Threads::Threads
find_package(OpenCV REQUIRED)                    # -> ${OpenCV_LIBS}, ${OpenCV_INCLUDE_DIRS}
find_package(OpenMP REQUIRED)



# ---- libigl (header-only includes) ----
# 如需自带的本地路径，按你的模版保持手动指定（若改用包管理器/子模块，请相应更新该变量）
set(LIBIGL_DIR "/public/home/zhangxiao005/chensan/package/libigl")

# ---- Sources: 递归收集所有 .cpp ----
# 注意：使用 GLOB_RECURSE + CONFIGURE_DEPENDS，方便新增源码时自动触发重扫
file(GLOB_RECURSE PROJECT_SOURCES CONFIGURE_DEPENDS
  "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp"
)

# 排除所有生成目录（尤其是 build/ 与 CMakeFiles/）
list(FILTER PROJECT_SOURCES EXCLUDE REGEX "^${CMAKE_BINARY_DIR}/")
list(FILTER PROJECT_SOURCES EXCLUDE REGEX "/CMakeFiles/")

# 如果你把 build 放在源码树内，还可以再保险地排除名为 build 的路径：
list(FILTER PROJECT_SOURCES EXCLUDE REGEX "/build/")
# 可执行目标
add_executable(main
  ${PROJECT_SOURCES}
)

# 头文件搜索路径（当前源码根、libigl、OpenCV）
target_include_directories(main
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${LIBIGL_DIR}/include
    ${OpenCV_INCLUDE_DIRS}
)

# 统一 keyword 签名链接依赖
target_link_libraries(main
  PRIVATE
    CGAL::CGAL
    Eigen3::Eigen
    Threads::Threads
    ${OpenCV_LIBS}
    OpenMP::OpenMP_CXX
)
if(DEFINED ENV{CONDA_PREFIX})
  target_include_directories(main PRIVATE $ENV{CONDA_PREFIX}/include)
  link_directories($ENV{CONDA_PREFIX}/lib)
endif()

# 关闭警告（按你的模版）
target_compile_options(main PRIVATE -w)

# 可选：针对 Release 优化（如不需要可删除）
if(CMAKE_BUILD_TYPE STREQUAL "Release")
  target_compile_definitions(main PRIVATE NDEBUG)
endif()
