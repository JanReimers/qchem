// Match a wave at a sphere's surface: find a and b so that a u + b v has a given value and a given slope.
import std;
import qchem.Matrix2D;

int main()
{
    const rmat2d_t M(0.8, 0.3,                                   // the values of u and v at the surface
                     0.5, -1.0);                                 // their slopes
    const rvec2d_t wanted(1.0, 0.0);
    const rvec2d_t ab = Invert(M)*wanted;
    return norm(M*ab - wanted) < 1e-15 ? 0 : 1;
}
