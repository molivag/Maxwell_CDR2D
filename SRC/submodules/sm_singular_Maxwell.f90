submodule(BoundVal) SingularSolMaxwell
  use param
  use geometry
  implicit none
  contains
  module procedure CalculateSingularSolution
    implicit none
    ! double precision, intent(in):: x, y
    ! double precision, intent(out):: ux, uy
    double precision    :: r_squared, r, aa, pow

    ! write(*,*) 'Esto es x-coor',x
    ! write(*,*) 'Esto es y-coor',y

    r_squared = (x**2 + y**2)
    r = sqrt(r_squared)
    aa = (2.0*n_val/3.0)
    pow = ((2*n_val/3)-1)
    
    ! Aquí se realiza el cálculo de ux y uy
    if (r == 0) then
      print *, "Indeterminado: x e y son ambos 0 y el exponente es negativo."
      ux = 1.0
      uy = 1.0
    else 
      ux = aa * (r_squared**pow) * (y/r)
      uy = aa * (r_squared**pow) * (x/r)
    endif


  end procedure CalculateSingularSolution

end submodule SingularSolMaxwell

