// The libMesh Finite Element Library.
// Copyright (C) 2002-2026 Benjamin S. Kirk, John W. Peterson, Roy H. Stogner

// This library is free software; you can redistribute it and/or
// modify it under the terms of the GNU Lesser General Public
// License as published by the Free Software Foundation; either
// version 2.1 of the License, or (at your option) any later version.

// This library is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// Lesser General Public License for more details.

// You should have received a copy of the GNU Lesser General Public
// License along with this library; if not, write to the Free Software
// Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA



// Local includes
#include "libmesh/dof_map.h"
#include "libmesh/elem.h"
#include "libmesh/fe.h"
#include "libmesh/fe_interface.h"
#include "libmesh/fe_macro.h"
#include "libmesh/int_range.h"
#include "libmesh/tensor_value.h"


namespace libMesh
{


LIBMESH_DEFAULT_VECTORIZED_FE(0,LAGRANGE_VEC)
LIBMESH_DEFAULT_VECTORIZED_FE(1,LAGRANGE_VEC)
LIBMESH_DEFAULT_VECTORIZED_FE(2,LAGRANGE_VEC)
LIBMESH_DEFAULT_VECTORIZED_FE(3,LAGRANGE_VEC)
LIBMESH_DEFAULT_VECTORIZED_FE(0,L2_LAGRANGE_VEC)
LIBMESH_DEFAULT_VECTORIZED_FE(1,L2_LAGRANGE_VEC)
LIBMESH_DEFAULT_VECTORIZED_FE(2,L2_LAGRANGE_VEC)
LIBMESH_DEFAULT_VECTORIZED_FE(3,L2_LAGRANGE_VEC)


// ------------------------------------------------------------
// Lagrange-specific implementations


// Anonymous namespace for local helper functions
namespace {
void lagrange_vec_nodal_soln(const Elem * elem,
                             const Order order,
                             const std::vector<Number> & elem_soln,
                             const int dim,
                             std::vector<Number> &       nodal_soln,
                             const bool add_p_level)
{
  // LAGRANGE_VEC interleaves dim components, each of which is a
  // LAGRANGE solution
  std::vector<Number> component_soln(elem_soln.size() / dim),
    component_nodal_soln;

  for (const auto d : make_range(dim))
    {
      for (const auto i : index_range(component_soln))
        component_soln[i] = elem_soln[dim*i + d];

      FEInterface::nodal_soln(dim, FEType(order, LAGRANGE), elem,
                              component_soln, component_nodal_soln,
                              add_p_level);

      nodal_soln.resize(dim*component_nodal_soln.size());

      for (const auto n : index_range(component_nodal_soln))
        nodal_soln[dim*n + d] = component_nodal_soln[n];
    }
}

} // anonymous namespace


  // Do full-specialization for every dimension, instead
  // of explicit instantiation at the end of this file.
  // This could be macro-ified so that it fits on one line...
LIBMESH_FE_NODAL_SOLN_DIM(LAGRANGE_VEC, (FE<0, LAGRANGE>::nodal_soln), 0)
LIBMESH_FE_NODAL_SOLN_DIM(LAGRANGE_VEC, (FE<1, LAGRANGE>::nodal_soln), 1)

template <>
void FE<2,LAGRANGE_VEC>::nodal_soln(const Elem * elem,
                                    const Order order,
                                    const std::vector<Number> & elem_soln,
                                    std::vector<Number> & nodal_soln,
                                    const bool add_p_level,
                                    const unsigned)
{ lagrange_vec_nodal_soln(elem, order, elem_soln, 2 /*dim*/, nodal_soln, add_p_level); }

template <>
void FE<3,LAGRANGE_VEC>::nodal_soln(const Elem * elem,
                                    const Order order,
                                    const std::vector<Number> & elem_soln,
                                    std::vector<Number> & nodal_soln,
                                    const bool add_p_level,
                                    const unsigned)
{ lagrange_vec_nodal_soln(elem, order, elem_soln, 3 /*dim*/, nodal_soln, add_p_level); }

LIBMESH_FE_SIDE_NODAL_SOLN(LAGRANGE_VEC)

LIBMESH_FE_NODAL_SOLN_DIM(L2_LAGRANGE_VEC, (FE<0, LAGRANGE_VEC>::nodal_soln), 0)
LIBMESH_FE_NODAL_SOLN_DIM(L2_LAGRANGE_VEC, (FE<1, LAGRANGE_VEC>::nodal_soln), 1)
LIBMESH_FE_NODAL_SOLN_DIM(L2_LAGRANGE_VEC, (FE<2, LAGRANGE_VEC>::nodal_soln), 2)
LIBMESH_FE_NODAL_SOLN_DIM(L2_LAGRANGE_VEC, (FE<3, LAGRANGE_VEC>::nodal_soln), 3)

LIBMESH_FE_SIDE_NODAL_SOLN(L2_LAGRANGE_VEC)


// Specialize for shape function routines by leveraging scalar LAGRANGE elements

// 0-D
template <> RealGradient FE<0,LAGRANGE_VEC>::shape(const ElemType type, const Order order,
                                                   const unsigned int i, const Point & p)
{
  Real value = FE<0,LAGRANGE>::shape( type, order, i, p );
  return libMesh::RealGradient( value );
}
template <> RealGradient FE<0,LAGRANGE_VEC>::shape_deriv(const ElemType type, const Order order,
                                                         const unsigned int i, const unsigned int j,
                                                         const Point & p)
{
  Real value = FE<0,LAGRANGE>::shape_deriv( type, order, i, j, p );
  return libMesh::RealGradient( value );
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

template <> RealGradient FE<0,LAGRANGE_VEC>::shape_second_deriv(const ElemType type, const Order order,
                                                                const unsigned int i, const unsigned int j,
                                                                const Point & p)
{
  Real value = FE<0,LAGRANGE>::shape_second_deriv( type, order, i, j, p );
  return libMesh::RealGradient( value );
}
#endif

template <> RealGradient FE<0,L2_LAGRANGE_VEC>::shape(const ElemType type, const Order order,
                                                      const unsigned int i, const Point & p)
{
  return FE<0,LAGRANGE_VEC>::shape(type, order, i, p);
}
template <> RealGradient FE<0,L2_LAGRANGE_VEC>::shape_deriv(const ElemType type, const Order order,
                                                            const unsigned int i, const unsigned int j,
                                                            const Point & p)
{
  return FE<0,LAGRANGE_VEC>::shape_deriv(type, order, i, j, p);
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

template <> RealGradient FE<0,L2_LAGRANGE_VEC>::shape_second_deriv(const ElemType type, const Order order,
                                                                   const unsigned int i, const unsigned int j,
                                                                   const Point & p)
{
  return FE<0,LAGRANGE_VEC>::shape_second_deriv(type, order, i, j, p);
}
#endif

// 1-D
template <> RealGradient FE<1,LAGRANGE_VEC>::shape(const ElemType type, const Order order,
                                                   const unsigned int i, const Point & p)
{
  Real value = FE<1,LAGRANGE>::shape( type, order, i, p );
  return libMesh::RealGradient( value );
}
template <> RealGradient FE<1,LAGRANGE_VEC>::shape_deriv(const ElemType type, const Order order,
                                                         const unsigned int i, const unsigned int j,
                                                         const Point & p)
{
  Real value = FE<1,LAGRANGE>::shape_deriv( type, order, i, j, p );
  return libMesh::RealGradient( value );
}
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
template <> RealGradient FE<1,LAGRANGE_VEC>::shape_second_deriv(const ElemType type, const Order order,
                                                                const unsigned int i, const unsigned int j,
                                                                const Point & p)
{
  Real value = FE<1,LAGRANGE>::shape_second_deriv( type, order, i, j, p );
  return libMesh::RealGradient( value );
}

#endif

template <> RealGradient FE<1,L2_LAGRANGE_VEC>::shape(const ElemType type, const Order order,
                                                      const unsigned int i, const Point & p)
{
  return FE<1,LAGRANGE_VEC>::shape(type, order, i, p);
}
template <> RealGradient FE<1,L2_LAGRANGE_VEC>::shape_deriv(const ElemType type, const Order order,
                                                            const unsigned int i, const unsigned int j,
                                                            const Point & p)
{
  return FE<1,LAGRANGE_VEC>::shape_deriv(type, order, i, j, p);
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

template <> RealGradient FE<1,L2_LAGRANGE_VEC>::shape_second_deriv(const ElemType type, const Order order,
                                                                   const unsigned int i, const unsigned int j,
                                                                   const Point & p)
{
  return FE<1,LAGRANGE_VEC>::shape_second_deriv(type, order, i, j, p);
}
#endif

// 2-D
template <> RealGradient FE<2,LAGRANGE_VEC>::shape(const ElemType type, const Order order,
                                                   const unsigned int i, const Point & p)
{
  Real value = FE<2,LAGRANGE>::shape( type, order, i/2, p );

  switch( i%2 )
    {
    case 0:
      return libMesh::RealGradient( value );

    case 1:
      return libMesh::RealGradient( Real(0), value );

    default:
      libmesh_error_msg("i%2 must be either 0 or 1!");
    }

  //dummy
  return libMesh::RealGradient();
}
template <> RealGradient FE<2,LAGRANGE_VEC>::shape_deriv(const ElemType type, const Order order,
                                                         const unsigned int i, const unsigned int j,
                                                         const Point & p)
{
  Real value = FE<2,LAGRANGE>::shape_deriv( type, order, i/2, j, p );

  switch( i%2 )
    {
    case 0:
      return libMesh::RealGradient( value );

    case 1:
      return libMesh::RealGradient( Real(0), value );

    default:
      libmesh_error_msg("i%2 must be either 0 or 1!");
    }

  //dummy
  return libMesh::RealGradient();
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
template <> RealGradient FE<2,LAGRANGE_VEC>::shape_second_deriv(const ElemType type, const Order order,
                                                                const unsigned int i, const unsigned int j,
                                                                const Point & p)
{
  Real value = FE<2,LAGRANGE>::shape_second_deriv( type, order, i/2, j, p );

  switch( i%2 )
    {
    case 0:
      return libMesh::RealGradient( value );

    case 1:
      return libMesh::RealGradient( Real(0), value );

    default:
      libmesh_error_msg("i%2 must be either 0 or 1!");
    }

  //dummy
  return libMesh::RealGradient();
}

#endif

template <> RealGradient FE<2,L2_LAGRANGE_VEC>::shape(const ElemType type, const Order order,
                                                      const unsigned int i, const Point & p)
{
  return FE<2,LAGRANGE_VEC>::shape(type, order, i, p);
}

template <> RealGradient FE<2,L2_LAGRANGE_VEC>::shape_deriv(const ElemType type, const Order order,
                                                            const unsigned int i, const unsigned int j,
                                                            const Point & p)
{
  return FE<2,LAGRANGE_VEC>::shape_deriv(type, order, i, j, p);
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
template <> RealGradient FE<2,L2_LAGRANGE_VEC>::shape_second_deriv(const ElemType type, const Order order,
                                                                   const unsigned int i, const unsigned int j,
                                                                   const Point & p)
{
  return FE<2,LAGRANGE_VEC>::shape_second_deriv(type, order, i, j, p);
}

#endif

// 3-D
template <> RealGradient FE<3,LAGRANGE_VEC>::shape(const ElemType type, const Order order,
                                                   const unsigned int i, const Point & p)
{
  Real value = FE<3,LAGRANGE>::shape( type, order, i/3, p );

  switch( i%3 )
    {
    case 0:
      return libMesh::RealGradient( value );

    case 1:
      return libMesh::RealGradient( Real(0), value );

    case 2:
      return libMesh::RealGradient( Real(0), Real(0), value );

    default:
      libmesh_error_msg("i%3 must be 0, 1, or 2!");
    }

  //dummy
  return libMesh::RealGradient();
}
template <> RealGradient FE<3,LAGRANGE_VEC>::shape_deriv(const ElemType type, const Order order,
                                                         const unsigned int i, const unsigned int j,
                                                         const Point & p)
{
  Real value = FE<3,LAGRANGE>::shape_deriv( type, order, i/3, j, p );

  switch( i%3 )
    {
    case 0:
      return libMesh::RealGradient( value );

    case 1:
      return libMesh::RealGradient( Real(0), value );

    case 2:
      return libMesh::RealGradient( Real(0), Real(0), value );

    default:
      libmesh_error_msg("i%3 must be 0, 1, or 2!");
    }

  //dummy
  return libMesh::RealGradient();
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

template <> RealGradient FE<3,LAGRANGE_VEC>::shape_second_deriv(const ElemType type, const Order order,
                                                                const unsigned int i, const unsigned int j,
                                                                const Point & p)
{
  Real value = FE<3,LAGRANGE>::shape_second_deriv( type, order, i/3, j, p );

  switch( i%3 )
    {
    case 0:
      return libMesh::RealGradient( value );

    case 1:
      return libMesh::RealGradient( Real(0), value );

    case 2:
      return libMesh::RealGradient( Real(0), Real(0), value );

    default:
      libmesh_error_msg("i%3 must be 0, 1, or 2!");
    }

  //dummy
  return libMesh::RealGradient();
}

#endif

template <> RealGradient FE<3,L2_LAGRANGE_VEC>::shape(const ElemType type, const Order order,
                                                      const unsigned int i, const Point & p)
{
  return FE<3,LAGRANGE_VEC>::shape(type, order, i, p);
}

template <> RealGradient FE<3,L2_LAGRANGE_VEC>::shape_deriv(const ElemType type, const Order order,
                                                            const unsigned int i, const unsigned int j,
                                                            const Point & p)
{
  return FE<3,LAGRANGE_VEC>::shape_deriv(type, order, i, j, p);
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
template <> RealGradient FE<3,L2_LAGRANGE_VEC>::shape_second_deriv(const ElemType type, const Order order,
                                                                   const unsigned int i, const unsigned int j,
                                                                   const Point & p)
{
  return FE<3,LAGRANGE_VEC>::shape_second_deriv(type, order, i, j, p);
}

#endif


// 0-D
template <> RealGradient FE<0,LAGRANGE_VEC>::shape(const Elem * elem, const Order order,
                                                   const unsigned int i, const Point & p,
                                                   const bool add_p_level)
{
  Real value = FE<0,LAGRANGE>::shape( elem->type(), order + add_p_level*elem->p_level(), i, p);
  return libMesh::RealGradient( value );
}
template <> RealGradient FE<0,LAGRANGE_VEC>::shape_deriv(const Elem * elem, const Order order,
                                                         const unsigned int i, const unsigned int j,
                                                         const Point & p,
                                                         const bool add_p_level)
{
  Real value = FE<0,LAGRANGE>::shape_deriv( elem->type(), order + add_p_level*elem->p_level(), i, j, p);
  return libMesh::RealGradient( value );
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

template <> RealGradient FE<0,LAGRANGE_VEC>::shape_second_deriv(const Elem * elem, const Order order,
                                                                const unsigned int i, const unsigned int j,
                                                                const Point & p,
                                                                const bool add_p_level)
{
  Real value = FE<0,LAGRANGE>::shape_second_deriv( elem->type(), order + add_p_level*elem->p_level(), i, j, p);
  return libMesh::RealGradient( value );
}

#endif

template <> RealGradient FE<0,L2_LAGRANGE_VEC>::shape(const Elem * elem, const Order order,
                                                      const unsigned int i, const Point & p,
                                                      const bool add_p_level)
{
  return FE<0,LAGRANGE_VEC>::shape(elem, order, i, p, add_p_level);
}
template <> RealGradient FE<0,L2_LAGRANGE_VEC>::shape_deriv(const Elem * elem, const Order order,
                                                            const unsigned int i, const unsigned int j,
                                                            const Point & p,
                                                            const bool add_p_level)
{
  return FE<0,LAGRANGE_VEC>::shape_deriv(elem, order, i, j, p, add_p_level);
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

template <> RealGradient FE<0,L2_LAGRANGE_VEC>::shape_second_deriv(const Elem * elem, const Order order,
                                                                   const unsigned int i, const unsigned int j,
                                                                   const Point & p,
                                                                   const bool add_p_level)
{
  return FE<0,LAGRANGE_VEC>::shape_second_deriv(elem, order, i, j, p, add_p_level);
}

#endif

// 1-D
template <> RealGradient FE<1,LAGRANGE_VEC>::shape(const Elem * elem, const Order order,
                                                   const unsigned int i, const Point & p,
                                                   const bool add_p_level)
{
  Real value = FE<1,LAGRANGE>::shape( elem->type(), order + add_p_level*elem->p_level(), i, p);
  return libMesh::RealGradient( value );
}
template <> RealGradient FE<1,LAGRANGE_VEC>::shape_deriv(const Elem * elem, const Order order,
                                                         const unsigned int i, const unsigned int j,
                                                         const Point & p,
                                                         const bool add_p_level)
{
  Real value = FE<1,LAGRANGE>::shape_deriv( elem->type(), order + add_p_level*elem->p_level(), i, j, p);
  return libMesh::RealGradient( value );
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
template <> RealGradient FE<1,LAGRANGE_VEC>::shape_second_deriv(const Elem * elem, const Order order,
                                                                const unsigned int i, const unsigned int j,
                                                                const Point & p,
                                                                const bool add_p_level)
{
  Real value = FE<1,LAGRANGE>::shape_second_deriv( elem->type(), order + add_p_level*elem->p_level(), i, j, p);
  return libMesh::RealGradient( value );
}

#endif

template <> RealGradient FE<1,L2_LAGRANGE_VEC>::shape(const Elem * elem, const Order order,
                                                      const unsigned int i, const Point & p,
                                                      const bool add_p_level)
{
  return FE<1,LAGRANGE_VEC>::shape(elem, order, i, p, add_p_level);
}
template <> RealGradient FE<1,L2_LAGRANGE_VEC>::shape_deriv(const Elem * elem, const Order order,
                                                            const unsigned int i, const unsigned int j,
                                                            const Point & p,
                                                            const bool add_p_level)
{
  return FE<1,LAGRANGE_VEC>::shape_deriv(elem, order, i, j, p, add_p_level);
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

template <> RealGradient FE<1,L2_LAGRANGE_VEC>::shape_second_deriv(const Elem * elem, const Order order,
                                                                   const unsigned int i, const unsigned int j,
                                                                   const Point & p,
                                                                   const bool add_p_level)
{
  return FE<1,LAGRANGE_VEC>::shape_second_deriv(elem, order, i, j, p, add_p_level);
}

#endif

// 2-D
template <> RealGradient FE<2,LAGRANGE_VEC>::shape(const Elem * elem, const Order order,
                                                   const unsigned int i, const Point & p,
                                                   const bool add_p_level)
{
  Real value = FE<2,LAGRANGE>::shape( elem->type(), order + add_p_level*elem->p_level(), i/2, p );

  switch( i%2 )
    {
    case 0:
      return libMesh::RealGradient( value );

    case 1:
      return libMesh::RealGradient( Real(0), value );

    default:
      libmesh_error_msg("i%2 must be either 0 or 1!");
    }

  //dummy
  return libMesh::RealGradient();
}
template <> RealGradient FE<2,LAGRANGE_VEC>::shape_deriv(const Elem * elem, const Order order,
                                                         const unsigned int i, const unsigned int j,
                                                         const Point & p,
                                                         const bool add_p_level)
{
  Real value = FE<2,LAGRANGE>::shape_deriv( elem->type(), order + add_p_level*elem->p_level(), i/2, j, p );

  switch( i%2 )
    {
    case 0:
      return libMesh::RealGradient( value );

    case 1:
      return libMesh::RealGradient( Real(0), value );

    default:
      libmesh_error_msg("i%2 must be either 0 or 1!");
    }

  //dummy
  return libMesh::RealGradient();
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
template <> RealGradient FE<2,LAGRANGE_VEC>::shape_second_deriv(const Elem * elem, const Order order,
                                                                const unsigned int i, const unsigned int j,
                                                                const Point & p,
                                                                const bool add_p_level)
{
  Real value = FE<2,LAGRANGE>::shape_second_deriv( elem->type(), order + add_p_level*elem->p_level(), i/2, j, p );

  switch( i%2 )
    {
    case 0:
      return libMesh::RealGradient( value );

    case 1:
      return libMesh::RealGradient( Real(0), value );

    default:
      libmesh_error_msg("i%2 must be either 0 or 1!");
    }

  //dummy
  return libMesh::RealGradient();
}

#endif

template <> RealGradient FE<2,L2_LAGRANGE_VEC>::shape(const Elem * elem, const Order order,
                                                      const unsigned int i, const Point & p,
                                                      const bool add_p_level)
{
  return FE<2,LAGRANGE_VEC>::shape(elem, order, i, p, add_p_level);
}
template <> RealGradient FE<2,L2_LAGRANGE_VEC>::shape_deriv(const Elem * elem, const Order order,
                                                            const unsigned int i, const unsigned int j,
                                                            const Point & p,
                                                            const bool add_p_level)
{
  return FE<2,LAGRANGE_VEC>::shape_deriv(elem, order, i, j, p, add_p_level);
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

template <> RealGradient FE<2,L2_LAGRANGE_VEC>::shape_second_deriv(const Elem * elem, const Order order,
                                                                   const unsigned int i, const unsigned int j,
                                                                   const Point & p,
                                                                   const bool add_p_level)
{
  return FE<2,LAGRANGE_VEC>::shape_second_deriv(elem, order, i, j, p, add_p_level);
}

#endif

// 3-D
template <> RealGradient FE<3,LAGRANGE_VEC>::shape(const Elem * elem, const Order order,
                                                   const unsigned int i, const Point & p,
                                                   const bool add_p_level)
{
  Real value = FE<3,LAGRANGE>::shape( elem->type(), order + add_p_level*elem->p_level(), i/3, p );

  switch( i%3 )
    {
    case 0:
      return libMesh::RealGradient( value );

    case 1:
      return libMesh::RealGradient( Real(0), value );

    case 2:
      return libMesh::RealGradient( Real(0), Real(0), value );

    default:
      libmesh_error_msg("i%3 must be 0, 1, or 2!");
    }

  //dummy
  return libMesh::RealGradient();
}
template <> RealGradient FE<3,LAGRANGE_VEC>::shape_deriv(const Elem * elem, const Order order,
                                                         const unsigned int i, const unsigned int j,
                                                         const Point & p,
                                                         const bool add_p_level)
{
  Real value = FE<3,LAGRANGE>::shape_deriv( elem->type(), order + add_p_level*elem->p_level(), i/3, j, p );

  switch( i%3 )
    {
    case 0:
      return libMesh::RealGradient( value );

    case 1:
      return libMesh::RealGradient( Real(0), value );

    case 2:
      return libMesh::RealGradient( Real(0), Real(0), value );

    default:
      libmesh_error_msg("i%3 must be 0, 1, or 2!");
    }

  //dummy
  return libMesh::RealGradient();
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

template <> RealGradient FE<3,LAGRANGE_VEC>::shape_second_deriv(const Elem * elem, const Order order,
                                                                const unsigned int i, const unsigned int j,
                                                                const Point & p,
                                                                const bool add_p_level)
{
  Real value = FE<3,LAGRANGE>::shape_second_deriv( elem->type(), order + add_p_level*elem->p_level(), i/3, j, p );

  switch( i%3 )
    {
    case 0:
      return libMesh::RealGradient( value );

    case 1:
      return libMesh::RealGradient( Real(0), value );

    case 2:
      return libMesh::RealGradient( Real(0), Real(0), value );

    default:
      libmesh_error_msg("i%3 must be 0, 1, or 2!");
    }

  //dummy
  return libMesh::RealGradient();
}

#endif

template <> RealGradient FE<3,L2_LAGRANGE_VEC>::shape(const Elem * elem, const Order order,
                                                      const unsigned int i, const Point & p,
                                                      const bool add_p_level)
{
  return FE<3,LAGRANGE_VEC>::shape(elem, order, i, p, add_p_level);
}
template <> RealGradient FE<3,L2_LAGRANGE_VEC>::shape_deriv(const Elem * elem, const Order order,
                                                            const unsigned int i, const unsigned int j,
                                                            const Point & p,
                                                            const bool add_p_level)
{
  return FE<3,LAGRANGE_VEC>::shape_deriv(elem, order, i, j, p, add_p_level);
}

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

template <> RealGradient FE<3,L2_LAGRANGE_VEC>::shape_second_deriv(const Elem * elem, const Order order,
                                                                   const unsigned int i, const unsigned int j,
                                                                   const Point & p,
                                                                   const bool add_p_level)
{
  return FE<3,LAGRANGE_VEC>::shape_second_deriv(elem, order, i, j, p, add_p_level);
}

#endif

// Do full-specialization for every dimension, instead
// of explicit instantiation at the end of this function.
template <> unsigned int FE<0,LAGRANGE_VEC>::n_dofs(const ElemType t, const Order o) { return FE<0,LAGRANGE>::n_dofs(t,o); }
template <> unsigned int FE<1,LAGRANGE_VEC>::n_dofs(const ElemType t, const Order o) { return FE<1,LAGRANGE>::n_dofs(t,o); }
template <> unsigned int FE<2,LAGRANGE_VEC>::n_dofs(const ElemType t, const Order o) { return 2*FE<2,LAGRANGE>::n_dofs(t,o); }
template <> unsigned int FE<3,LAGRANGE_VEC>::n_dofs(const ElemType t, const Order o) { return 3*FE<3,LAGRANGE>::n_dofs(t,o); }

template <> unsigned int FE<0,LAGRANGE_VEC>::n_dofs(const Elem * e, const Order o) { return FE<0,LAGRANGE>::n_dofs(e,o); }
template <> unsigned int FE<1,LAGRANGE_VEC>::n_dofs(const Elem * e, const Order o) { return FE<1,LAGRANGE>::n_dofs(e,o); }
template <> unsigned int FE<2,LAGRANGE_VEC>::n_dofs(const Elem * e, const Order o) { return 2*FE<2,LAGRANGE>::n_dofs(e,o); }
template <> unsigned int FE<3,LAGRANGE_VEC>::n_dofs(const Elem * e, const Order o) { return 3*FE<3,LAGRANGE>::n_dofs(e,o); }

template <> unsigned int FE<0,L2_LAGRANGE_VEC>::n_dofs(const ElemType t, const Order o) { return FE<0,L2_LAGRANGE>::n_dofs(t,o); }
template <> unsigned int FE<1,L2_LAGRANGE_VEC>::n_dofs(const ElemType t, const Order o) { return FE<1,L2_LAGRANGE>::n_dofs(t,o); }
template <> unsigned int FE<2,L2_LAGRANGE_VEC>::n_dofs(const ElemType t, const Order o) { return 2*FE<2,L2_LAGRANGE>::n_dofs(t,o); }
template <> unsigned int FE<3,L2_LAGRANGE_VEC>::n_dofs(const ElemType t, const Order o) { return 3*FE<3,L2_LAGRANGE>::n_dofs(t,o); }

template <> unsigned int FE<0,L2_LAGRANGE_VEC>::n_dofs(const Elem * e, const Order o) { return FE<0,L2_LAGRANGE>::n_dofs(e,o); }
template <> unsigned int FE<1,L2_LAGRANGE_VEC>::n_dofs(const Elem * e, const Order o) { return FE<1,L2_LAGRANGE>::n_dofs(e,o); }
template <> unsigned int FE<2,L2_LAGRANGE_VEC>::n_dofs(const Elem * e, const Order o) { return 2*FE<2,L2_LAGRANGE>::n_dofs(e,o); }
template <> unsigned int FE<3,L2_LAGRANGE_VEC>::n_dofs(const Elem * e, const Order o) { return 3*FE<3,L2_LAGRANGE>::n_dofs(e,o); }


// Do full-specialization for every dimension, instead
// of explicit instantiation at the end of this function.
template <> unsigned int FE<0,LAGRANGE_VEC>::n_dofs_at_node(const ElemType t, const Order o, const unsigned int n) { return FE<0,LAGRANGE>::n_dofs_at_node(t,o,n); }
template <> unsigned int FE<1,LAGRANGE_VEC>::n_dofs_at_node(const ElemType t, const Order o, const unsigned int n) { return FE<1,LAGRANGE>::n_dofs_at_node(t,o,n); }
template <> unsigned int FE<2,LAGRANGE_VEC>::n_dofs_at_node(const ElemType t, const Order o, const unsigned int n) { return 2*FE<2,LAGRANGE>::n_dofs_at_node(t,o,n); }
template <> unsigned int FE<3,LAGRANGE_VEC>::n_dofs_at_node(const ElemType t, const Order o, const unsigned int n) { return 3*FE<3,LAGRANGE>::n_dofs_at_node(t,o,n); }

template <> unsigned int FE<0,LAGRANGE_VEC>::n_dofs_at_node(const Elem & e, const Order o, const unsigned int n) { return FE<0,LAGRANGE>::n_dofs_at_node(e,o,n); }
template <> unsigned int FE<1,LAGRANGE_VEC>::n_dofs_at_node(const Elem & e, const Order o, const unsigned int n) { return FE<1,LAGRANGE>::n_dofs_at_node(e,o,n); }
template <> unsigned int FE<2,LAGRANGE_VEC>::n_dofs_at_node(const Elem & e, const Order o, const unsigned int n) { return 2*FE<2,LAGRANGE>::n_dofs_at_node(e,o,n); }
template <> unsigned int FE<3,LAGRANGE_VEC>::n_dofs_at_node(const Elem & e, const Order o, const unsigned int n) { return 3*FE<3,LAGRANGE>::n_dofs_at_node(e,o,n); }

template <> unsigned int FE<0,L2_LAGRANGE_VEC>::n_dofs_at_node(const ElemType, const Order, const unsigned int) { return 0; }
template <> unsigned int FE<1,L2_LAGRANGE_VEC>::n_dofs_at_node(const ElemType, const Order, const unsigned int) { return 0; }
template <> unsigned int FE<2,L2_LAGRANGE_VEC>::n_dofs_at_node(const ElemType, const Order, const unsigned int) { return 0; }
template <> unsigned int FE<3,L2_LAGRANGE_VEC>::n_dofs_at_node(const ElemType, const Order, const unsigned int) { return 0; }

template <> unsigned int FE<0,L2_LAGRANGE_VEC>::n_dofs_at_node(const Elem &, const Order, const unsigned int) { return 0; }
template <> unsigned int FE<1,L2_LAGRANGE_VEC>::n_dofs_at_node(const Elem &, const Order, const unsigned int) { return 0; }
template <> unsigned int FE<2,L2_LAGRANGE_VEC>::n_dofs_at_node(const Elem &, const Order, const unsigned int) { return 0; }
template <> unsigned int FE<3,L2_LAGRANGE_VEC>::n_dofs_at_node(const Elem &, const Order, const unsigned int) { return 0; }


// Lagrange elements have no dofs per element
// (just at the nodes)
template <> unsigned int FE<0,LAGRANGE_VEC>::n_dofs_per_elem(const ElemType, const Order) { return 0; }
template <> unsigned int FE<1,LAGRANGE_VEC>::n_dofs_per_elem(const ElemType, const Order) { return 0; }
template <> unsigned int FE<2,LAGRANGE_VEC>::n_dofs_per_elem(const ElemType, const Order) { return 0; }
template <> unsigned int FE<3,LAGRANGE_VEC>::n_dofs_per_elem(const ElemType, const Order) { return 0; }

template <> unsigned int FE<0,LAGRANGE_VEC>::n_dofs_per_elem(const Elem &, const Order) { return 0; }
template <> unsigned int FE<1,LAGRANGE_VEC>::n_dofs_per_elem(const Elem &, const Order) { return 0; }
template <> unsigned int FE<2,LAGRANGE_VEC>::n_dofs_per_elem(const Elem &, const Order) { return 0; }
template <> unsigned int FE<3,LAGRANGE_VEC>::n_dofs_per_elem(const Elem &, const Order) { return 0; }

// L2 Lagrange elements have all their dofs on the element
template <> unsigned int FE<0,L2_LAGRANGE_VEC>::n_dofs_per_elem(const ElemType t, const Order o) { return FE<0,L2_LAGRANGE_VEC>::n_dofs(t, o); }
template <> unsigned int FE<1,L2_LAGRANGE_VEC>::n_dofs_per_elem(const ElemType t, const Order o) { return FE<1,L2_LAGRANGE_VEC>::n_dofs(t, o); }
template <> unsigned int FE<2,L2_LAGRANGE_VEC>::n_dofs_per_elem(const ElemType t, const Order o) { return FE<2,L2_LAGRANGE_VEC>::n_dofs(t, o); }
template <> unsigned int FE<3,L2_LAGRANGE_VEC>::n_dofs_per_elem(const ElemType t, const Order o) { return FE<3,L2_LAGRANGE_VEC>::n_dofs(t, o); }

template <> unsigned int FE<0,L2_LAGRANGE_VEC>::n_dofs_per_elem(const Elem & e, const Order o) { return FE<0,L2_LAGRANGE_VEC>::n_dofs(&e, o); }
template <> unsigned int FE<1,L2_LAGRANGE_VEC>::n_dofs_per_elem(const Elem & e, const Order o) { return FE<1,L2_LAGRANGE_VEC>::n_dofs(&e, o); }
template <> unsigned int FE<2,L2_LAGRANGE_VEC>::n_dofs_per_elem(const Elem & e, const Order o) { return FE<2,L2_LAGRANGE_VEC>::n_dofs(&e, o); }
template <> unsigned int FE<3,L2_LAGRANGE_VEC>::n_dofs_per_elem(const Elem & e, const Order o) { return FE<3,L2_LAGRANGE_VEC>::n_dofs(&e, o); }

// Lagrange FEMs are always C^0 continuous
template <> FEContinuity FE<0,LAGRANGE_VEC>::get_continuity() const { return C_ZERO; }
template <> FEContinuity FE<1,LAGRANGE_VEC>::get_continuity() const { return C_ZERO; }
template <> FEContinuity FE<2,LAGRANGE_VEC>::get_continuity() const { return C_ZERO; }
template <> FEContinuity FE<3,LAGRANGE_VEC>::get_continuity() const { return C_ZERO; }

// L2 Lagrange FEMs are always discontinuous
template <> FEContinuity FE<0,L2_LAGRANGE_VEC>::get_continuity() const { return DISCONTINUOUS; }
template <> FEContinuity FE<1,L2_LAGRANGE_VEC>::get_continuity() const { return DISCONTINUOUS; }
template <> FEContinuity FE<2,L2_LAGRANGE_VEC>::get_continuity() const { return DISCONTINUOUS; }
template <> FEContinuity FE<3,L2_LAGRANGE_VEC>::get_continuity() const { return DISCONTINUOUS; }

// Lagrange FEMs are not hierarchic
template <> bool FE<0,LAGRANGE_VEC>::is_hierarchic() const { return false; }
template <> bool FE<1,LAGRANGE_VEC>::is_hierarchic() const { return false; }
template <> bool FE<2,LAGRANGE_VEC>::is_hierarchic() const { return false; }
template <> bool FE<3,LAGRANGE_VEC>::is_hierarchic() const { return false; }
template <> bool FE<0,L2_LAGRANGE_VEC>::is_hierarchic() const { return false; }
template <> bool FE<1,L2_LAGRANGE_VEC>::is_hierarchic() const { return false; }
template <> bool FE<2,L2_LAGRANGE_VEC>::is_hierarchic() const { return false; }
template <> bool FE<3,L2_LAGRANGE_VEC>::is_hierarchic() const { return false; }

// Lagrange FEM shapes do not need reinit (is this always true?)
template <> bool FE<0,LAGRANGE_VEC>::shapes_need_reinit() const { return false; }
template <> bool FE<1,LAGRANGE_VEC>::shapes_need_reinit() const { return false; }
template <> bool FE<2,LAGRANGE_VEC>::shapes_need_reinit() const { return false; }
template <> bool FE<3,LAGRANGE_VEC>::shapes_need_reinit() const { return false; }
template <> bool FE<0,L2_LAGRANGE_VEC>::shapes_need_reinit() const { return false; }
template <> bool FE<1,L2_LAGRANGE_VEC>::shapes_need_reinit() const { return false; }
template <> bool FE<2,L2_LAGRANGE_VEC>::shapes_need_reinit() const { return false; }
template <> bool FE<3,L2_LAGRANGE_VEC>::shapes_need_reinit() const { return false; }

// Methods for computing Lagrange constraints.  Note: we pass the
// dimension as the last argument to the anonymous helper function.
// Also note: we only need instantiations of this function for
// Dim==2 and 3.
#ifdef LIBMESH_ENABLE_AMR
template <>
void FE<2,LAGRANGE_VEC>::compute_constraints (DofConstraints & constraints,
                                              DofMap & dof_map,
                                              const unsigned int variable_number,
                                              const Elem * elem)
{ //libmesh_not_implemented();
  FEVectorBase::compute_proj_constraints(constraints, dof_map, variable_number, elem);
}

template <>
void FE<3,LAGRANGE_VEC>::compute_constraints (DofConstraints & constraints,
                                              DofMap & dof_map,
                                              const unsigned int variable_number,
                                              const Elem * elem)
{ //libmesh_not_implemented();
  FEVectorBase::compute_proj_constraints(constraints, dof_map, variable_number, elem);
}

template <>
void FE<2,L2_LAGRANGE_VEC>::compute_constraints (DofConstraints & constraints,
                                                 DofMap & dof_map,
                                                 const unsigned int variable_number,
                                                 const Elem * elem)
{ //libmesh_not_implemented();
  FEVectorBase::compute_proj_constraints(constraints, dof_map, variable_number, elem);
}

template <>
void FE<3,L2_LAGRANGE_VEC>::compute_constraints (DofConstraints & constraints,
                                                 DofMap & dof_map,
                                                 const unsigned int variable_number,
                                                 const Elem * elem)
{ //libmesh_not_implemented();
  FEVectorBase::compute_proj_constraints(constraints, dof_map, variable_number, elem);
}
#endif // LIBMESH_ENABLE_AMR

} // namespace libMesh
