// cmake/SpglibSmoke.cpp  Configure's proof that the spglib it found is the pinned one and works: its version, and diamond Si's space group
// (Fd-3m, 227).  Compiled and run by the root CMakeLists.txt against the found library; prints "<major>.<minor>.<micro> <number>".
#include <cstdio>
#include <spglib.h>
int main()
{
    // the fcc primitive cell, lattice vectors as COLUMNS (spglib's convention), two Si at 0 and 1/4
    const double lattice[3][3]={{0.0, 2.715, 2.715}, {2.715, 0.0, 2.715}, {2.715, 2.715, 0.0}};
    const double positions[2][3]={{0.0, 0.0, 0.0}, {0.25, 0.25, 0.25}};
    const int types[2]={14, 14};
    SpglibDataset* d=spg_get_dataset(lattice, positions, types, 2, 1e-5);
    const int number = d ? d->spacegroup_number : -1;
    if (d) spg_free_dataset(d);
    std::printf("%d.%d.%d %d\n", spg_get_major_version(), spg_get_minor_version(), spg_get_micro_version(), number);
    return number==227 ? 0 : 1;
}
