submodule(sourceTerm) rhs_Singular_Maxwell
  implicit none
  contains
  module procedure deri_Singular_Maxwell

  implicit none

  double precision  :: n, alpha, beta, ter1, exp1, exp2, rr
  double precision  :: dey_dydx, dex_dy2, dex_dx2, dey_dxdy
  double precision  :: dey_dx2, dex_dxdy, dex_dydx, dey_dy2
  
  beta  = Cu*lambda*(helem**2/ell**2)
  alpha = ell**2/lambda
  !!terms for derivatives
  n    = n_val
  ter1 = ( 4*n*(2*n-3) )/9
  exp1 = (2.*n-6.)/3.
  exp2 = (2.*n-9.)/3.
  rr   = (x**2 + y**2) 

  !!Derivatives in x-direction
  dey_dydx = ter1*y *rr**exp1+8.0*n*(2*n-3)*(2*n-6.0)*(1/27.0)*( x**2 * y )*rr**exp2
  dex_dy2  = ter1*y *rr**exp1+16.0*n*(2*n-3)*(2*n-6)*(1/27.) * y**3 *rr**exp2
  dex_dx2  = ter1*x *rr**exp1+8.0*n*(2*n-3)*(1/9)* x**3 *rr**exp2
  dey_dxdy = ter1*y *rr**exp1+8.0*n*(2*n-3)*(2*n-6.0)*(1/27.0)*( x**2 * y )*rr**exp2

  !Derivativ0.0  ! es in y-direction
  dey_dx2  = ter1*x *rr**exp1+8.0*n*(2*n-3)*(1/9.0)* x**3 * rr**exp2
  dex_dxdy = ter1*y *rr**exp1+8.0*n*(2*n-3)*(2*n-6.0)*(1/27.0)* x**2 * y*rr**exp2
  dex_dydx = ter1*y *rr**exp1+8.0*n*(2*n-3)*(2*n-6.0)*(1/27.0)* x**2 * y*rr**exp2
  dey_dy2  = ter1*y *rr**exp1+8.0*n*(2*n-3)*(1/9.0)* y**3 * rr**exp2

  !Source Term computation
  rhs(1) = force(1)*lambda*(dey_dydx-dex_dy2) + beta*(dex_dx2+dey_dxdy) 
  rhs(2) = force(2)*lambda*(dey_dx2+dex_dxdy) + beta*(dex_dydx+dey_dy2) 
  rhs(3) = force(3)
  end procedure deri_Singular_Maxwell
end submodule
