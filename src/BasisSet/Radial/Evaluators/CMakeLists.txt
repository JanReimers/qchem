# add_library(qcRadial_BS)
target_sources(qcRadial_BS PRIVATE
    Internal/Imp/Grouper.C
    Internal/Imp/Exponential_Evaluator.C
)
target_sources(qcRadial_BS PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    Evaluator.C
    Internal/Rk.C
    Internal/Grouper.C
    Internal/Exponential_Evaluator.C
    Internal/FillPower.C
)

add_subdirectory(BSpline)
add_subdirectory(Gaussian)
add_subdirectory(Slater)
