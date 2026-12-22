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


#ifndef LIBMESH_FE_MAP_IMPL_H
#define LIBMESH_FE_MAP_IMPL_H

// Definitions of the FEMap member templates that compute the map with
// a generic scalar type.  fe_map.C and fe_boundary.C instantiate them
// for Real, with Node pointers and with FEMap's own data or an
// FEMapData<Real>.  Code that calls them with another scalar type, e.g.
// a MetaPhysicL DualNumber, or with other node containers includes this
// header to instantiate them.
//
// With LIBMESH_ENABLE_SECOND_DERIVATIVES, compute_single_point_map()
// uses DenseMatrix<RealType> for the inverse map second derivatives of
// 2D elements in 3D space, so instantiating it for a RealType other
// than Real requires the DenseMatrix<RealType> members as well, e.g. from
// dense_matrix_impl.h and dense_matrix_base_impl.h.

// Local includes
#include "libmesh/fe_map.h"
#include "libmesh/dense_matrix.h"
#include "libmesh/dense_vector.h"
#include "libmesh/elem.h"
#include "libmesh/fe_interface.h"
#include "libmesh/int_range.h"
#include "libmesh/node.h"
#include "libmesh/tensor_value.h"

// C++ includes
#include <cstdlib> // *must* precede <cmath> for proper std:abs() on PGI, Sun Studio CC
#include <cmath> // for std::sqrt
#include <set>
#include <type_traits>

namespace libMesh
{

template <typename NodeContainer, typename MapData>
void FEMap::compute_single_point_map(const unsigned int dim,
                                     const std::vector<Real> & qw,
                                     const Elem * elem,
                                     unsigned int p,
                                     const NodeContainer & elem_nodes,
                                     bool compute_second_derivatives,
                                     const FEMapCalculations & calculations,
                                     MapData & data) const
{
  // The scalar type of the map, Real for an FEMap
  typedef typename decltype(data.JxW)::value_type RealType;

  using std::sqrt;

  libmesh_assert(elem);
  libmesh_assert(calculations_started);
#ifndef LIBMESH_ENABLE_SECOND_DERIVATIVES
  libmesh_assert(!compute_second_derivatives);
#endif

  // this parameter is only accounted for if LIBMESH_DIM==2.
  libmesh_ignore(compute_second_derivatives);

  if (calculations.calculate_xyz)
    libmesh_assert_equal_to(phi_map.size(), elem_nodes.size());

  auto check_for_degenerate_map =
    [this, elem, p, &calculations, &data]
    (RealType det_J) {
    if (det_J <= jacobian_tolerance)
      {
        // Don't call get_info() recursively if we're already
        // failing.  get_info() calls Elem::volume() which may
        // call FE::reinit() and trigger the same failure again.
        static bool failing = false;
        if (!failing)
          {
            failing = true;
            std::string elem_info = elem->get_info();
            failing = false;
            if (calculations.calculate_xyz)
              {
                libmesh_degenerate_mapping_msg
                  ("Jacobian " << det_J << " at or under tolerance " <<
                   jacobian_tolerance << " at point " << data.xyz[p] <<
                   " in element:\n" << elem_info);
              }
            else
              {
                // In this case xyz[p] is not defined, so don't
                // try to print it out.
                libmesh_degenerate_mapping_msg
                  ("Jacobian " << det_J << " at or under tolerance " <<
                   jacobian_tolerance << " at point index " << p <<
                   " in element:\n" << elem_info);
              }
          }
        else
          {
            // We were already failing when we called this, so just
            // stop the current computation and return with
            // incomplete results.
            return;
          }
      }
  };

  switch (dim)
    {
      //--------------------------------------------------------------------
      // 0D
    case 0:
      {
        const auto & elem_point = node_point(elem_nodes[0]);
        if (calculations.calculate_xyz)
          data.xyz[p] = elem_point;
        if (calculations.calculate_dxyz)
          {
            data.jac[p] = 1.0;
            data.JxW[p] = qw[p];
          }
        break;
      }

      //--------------------------------------------------------------------
      // 1D
    case 1:
      {
        // Clear the entities that will be summed
        if (calculations.calculate_xyz)
          data.xyz[p].zero();
        if (calculations.calculate_dxyz)
          data.dxyzdxi_map[p].zero();
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
        if (calculations.calculate_d2xyz)
          {
            data.d2xyzdxi2_map[p].zero();
            // Inverse map second derivatives
            data.d2xidxyz2_map[p].assign(6, 0.);
          }
#endif

        // compute x, dx, d2x at the quadrature point
        for (auto i : index_range(elem_nodes)) // sum over the nodes
          {
            // Reference to the point, helps eliminate
            // excessive temporaries in the inner loop
            const auto & elem_point = node_point(elem_nodes[i]);

            if (calculations.calculate_xyz)
              data.xyz[p].add_scaled          (elem_point, phi_map[i][p]    );
            if (calculations.calculate_dxyz)
              data.dxyzdxi_map[p].add_scaled  (elem_point, dphidxi_map[i][p]);
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
            if (calculations.calculate_d2xyz)
              data.d2xyzdxi2_map[p].add_scaled(elem_point, d2phidxi2_map[i][p]);
#endif
          }

        // Compute the jacobian
        //
        // 1D elements can live in 2D or 3D space.
        // The transformation matrix from local->global
        // coordinates is
        //
        // T = | dx/dxi |
        //     | dy/dxi |
        //     | dz/dxi |
        //
        // The generalized determinant of T (from the
        // so-called "normal" eqns.) is
        // jac = "det(T)" = sqrt(det(T'T))
        //
        // where T'= transpose of T, so
        //
        // jac = sqrt( (dx/dxi)^2 + (dy/dxi)^2 + (dz/dxi)^2 )

        if (calculations.calculate_dxyz)
          {
            data.jac[p] = data.dxyzdxi_map[p].norm();

            check_for_degenerate_map(data.jac[p]);

            // The inverse Jacobian entries also come from the
            // generalized inverse of T (see also the 2D element
            // living in 3D code).
            const RealType jacm2 = 1./data.jac[p]/data.jac[p];
            data.dxidx_map[p] = jacm2*data.dxyzdxi_map[p](0);
#if LIBMESH_DIM > 1
            data.dxidy_map[p] = jacm2*data.dxyzdxi_map[p](1);
#endif
#if LIBMESH_DIM > 2
            data.dxidz_map[p] = jacm2*data.dxyzdxi_map[p](2);
#endif

            data.JxW[p] = data.jac[p]*qw[p];
          }

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

        if (calculations.calculate_d2xyz)
          {
#if LIBMESH_DIM == 1
            // Compute inverse map second derivatives for 1D-element-living-in-1D case
            this->compute_inverse_map_second_derivs(p, data);
#elif LIBMESH_DIM == 2
            // Compute inverse map second derivatives for 1D-element-living-in-2D case
            // See JWP notes for details

            // numer = x_xi*x_{xi xi} + y_xi*y_{xi xi}
            RealType numer =
              data.dxyzdxi_map[p](0)*data.d2xyzdxi2_map[p](0) +
              data.dxyzdxi_map[p](1)*data.d2xyzdxi2_map[p](1);

            // denom = (x_xi)^2 + (y_xi)^2 must be >= 0.0
            RealType denom =
              data.dxyzdxi_map[p](0)*data.dxyzdxi_map[p](0) +
              data.dxyzdxi_map[p](1)*data.dxyzdxi_map[p](1);

            if (denom <= 0.0)
              {
                // Don't call print_info() recursively if we're already
                // failing.  print_info() calls Elem::volume() which may
                // call FE::reinit() and trigger the same failure again.
                static bool failing = false;
                if (!failing)
                  {
                    failing = true;
                    elem->print_info(libMesh::err);
                    failing = false;
                    libmesh_error_msg("Encountered invalid 1D element!");
                  }
                else
                  {
                    // We were already failing when we called this, so just
                    // stop the current computation and return with
                    // incomplete results.
                    return;
                  }
              }

            // xi_{x x}
            data.d2xidxyz2_map[p][0] = -numer * data.dxidx_map[p]*data.dxidx_map[p] / denom;

            // xi_{x y}
            data.d2xidxyz2_map[p][1] = -numer * data.dxidx_map[p]*data.dxidy_map[p] / denom;

            // xi_{y y}
            data.d2xidxyz2_map[p][3] = -numer * data.dxidy_map[p]*data.dxidy_map[p] / denom;

#elif LIBMESH_DIM == 3
            // Compute inverse map second derivatives for 1D-element-living-in-3D case
            // See JWP notes for details

            // numer = x_xi*x_{xi xi} + y_xi*y_{xi xi} + z_xi*z_{xi xi}
            RealType numer =
              data.dxyzdxi_map[p](0)*data.d2xyzdxi2_map[p](0) +
              data.dxyzdxi_map[p](1)*data.d2xyzdxi2_map[p](1) +
              data.dxyzdxi_map[p](2)*data.d2xyzdxi2_map[p](2);

            // denom = (x_xi)^2 + (y_xi)^2 + (z_xi)^2 must be >= 0.0
            RealType denom =
              data.dxyzdxi_map[p](0)*data.dxyzdxi_map[p](0) +
              data.dxyzdxi_map[p](1)*data.dxyzdxi_map[p](1) +
              data.dxyzdxi_map[p](2)*data.dxyzdxi_map[p](2);

            if (denom <= 0.0)
              {
                // Don't call print_info() recursively if we're already
                // failing.  print_info() calls Elem::volume() which may
                // call FE::reinit() and trigger the same failure again.
                static bool failing = false;
                if (!failing)
                  {
                    failing = true;
                    elem->print_info(libMesh::err);
                    failing = false;
                    libmesh_error_msg("Encountered invalid 1D element!");
                  }
                else
                  {
                    // We were already failing when we called this, so just
                    // stop the current computation and return with
                    // incomplete results.
                    return;
                  }
              }

            // xi_{x x}
            data.d2xidxyz2_map[p][0] = -numer * data.dxidx_map[p]*data.dxidx_map[p] / denom;

            // xi_{x y}
            data.d2xidxyz2_map[p][1] = -numer * data.dxidx_map[p]*data.dxidy_map[p] / denom;

            // xi_{x z}
            data.d2xidxyz2_map[p][2] = -numer * data.dxidx_map[p]*data.dxidz_map[p] / denom;

            // xi_{y y}
            data.d2xidxyz2_map[p][3] = -numer * data.dxidy_map[p]*data.dxidy_map[p] / denom;

            // xi_{y z}
            data.d2xidxyz2_map[p][4] = -numer * data.dxidy_map[p]*data.dxidz_map[p] / denom;

            // xi_{z z}
            data.d2xidxyz2_map[p][5] = -numer * data.dxidz_map[p]*data.dxidz_map[p] / denom;
#endif //LIBMESH_DIM == 3
          } // calculate_d2xyz

#endif // LIBMESH_ENABLE_SECOND_DERIVATIVES

        // done computing the map
        break;
      }


      //--------------------------------------------------------------------
      // 2D
    case 2:
      {
        //------------------------------------------------------------------
        // Compute the (x,y) values at the quadrature points,
        // the Jacobian at the quadrature points

        if (calculations.calculate_xyz)
          data.xyz[p].zero();

        if (calculations.calculate_dxyz)
          {
            data.dxyzdxi_map[p].zero();
            data.dxyzdeta_map[p].zero();
          }
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
        if (calculations.calculate_d2xyz)
          {
            data.d2xyzdxi2_map[p].zero();
            data.d2xyzdxideta_map[p].zero();
            data.d2xyzdeta2_map[p].zero();
            // Inverse map second derivatives
            data.d2xidxyz2_map[p].assign(6, 0.);
            data.d2etadxyz2_map[p].assign(6, 0.);
          }
#endif


        // compute (x,y) at the quadrature points, derivatives once
        for (auto i : index_range(elem_nodes)) // sum over the nodes
          {
            // Reference to the point, helps eliminate
            // excessive temporaries in the inner loop
            const auto & elem_point = node_point(elem_nodes[i]);

            if (calculations.calculate_xyz)
              data.xyz[p].add_scaled          (elem_point, phi_map[i][p]     );

            if (calculations.calculate_dxyz)
              {
                data.dxyzdxi_map[p].add_scaled      (elem_point, dphidxi_map[i][p] );
                data.dxyzdeta_map[p].add_scaled     (elem_point, dphideta_map[i][p]);
              }
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
            if (calculations.calculate_d2xyz)
              {
                data.d2xyzdxi2_map[p].add_scaled    (elem_point, d2phidxi2_map[i][p]);
                data.d2xyzdxideta_map[p].add_scaled (elem_point, d2phidxideta_map[i][p]);
                data.d2xyzdeta2_map[p].add_scaled   (elem_point, d2phideta2_map[i][p]);
              }
#endif
          }

        if (calculations.calculate_dxyz)
          {
            // compute the jacobian once
            const RealType dx_dxi = data.dxyzdxi_map[p](0),
              dx_deta = data.dxyzdeta_map[p](0),
              dy_dxi = data.dxyzdxi_map[p](1),
              dy_deta = data.dxyzdeta_map[p](1);

#if LIBMESH_DIM == 2
            // Compute the Jacobian.  This assumes the 2D face
            // lives in 2D space
            //
            // Symbolically, the matrix determinant is
            //
            //         | dx/dxi  dx/deta |
            // jac =   | dy/dxi  dy/deta |
            //
            // jac = dx/dxi*dy/deta - dx/deta*dy/dxi
            data.jac[p] = (dx_dxi*dy_deta - dx_deta*dy_dxi);

            check_for_degenerate_map(data.jac[p]);

            data.JxW[p] = data.jac[p]*qw[p];

            // Compute the shape function derivatives wrt x,y at the
            // quadrature points
            const RealType inv_jac = 1./data.jac[p];

            data.dxidx_map[p]  =  dy_deta*inv_jac; //dxi/dx  =  (1/J)*dy/deta
            data.dxidy_map[p]  = -dx_deta*inv_jac; //dxi/dy  = -(1/J)*dx/deta
            data.detadx_map[p] = -dy_dxi* inv_jac; //deta/dx = -(1/J)*dy/dxi
            data.detady_map[p] =  dx_dxi* inv_jac; //deta/dy =  (1/J)*dx/dxi

            data.dxidz_map[p] = data.detadz_map[p] = 0.;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
            if (compute_second_derivatives)
              this->compute_inverse_map_second_derivs(p, data);
#endif
#else // LIBMESH_DIM == 3

            const RealType dz_dxi = data.dxyzdxi_map[p](2),
              dz_deta = data.dxyzdeta_map[p](2);

            // Compute the Jacobian.  This assumes a 2D face in
            // 3D space.
            //
            // The transformation matrix T from local to global
            // coordinates is
            //
            //         | dx/dxi  dx/deta |
            //     T = | dy/dxi  dy/deta |
            //         | dz/dxi  dz/deta |
            // note det(T' T) = det(T')det(T) = det(T)det(T)
            // so det(T) = std::sqrt(det(T' T))
            //
            //----------------------------------------------
            // Notes:
            //
            //       dX = R dXi -> R'dX = R'R dXi
            // (R^-1)dX =   dXi    [(R'R)^-1 R']dX = dXi
            //
            // so R^-1 = (R'R)^-1 R'
            //
            // and R^-1 R = (R'R)^-1 R'R = I.
            //
            const RealType g11 = (dx_dxi*dx_dxi +
                                  dy_dxi*dy_dxi +
                                  dz_dxi*dz_dxi);

            const RealType g12 = (dx_dxi*dx_deta +
                                  dy_dxi*dy_deta +
                                  dz_dxi*dz_deta);

            const RealType g21 = g12;

            const RealType g22 = (dx_deta*dx_deta +
                                  dy_deta*dy_deta +
                                  dz_deta*dz_deta);

            const RealType det = (g11*g22 - g12*g21);

            check_for_degenerate_map(det);

            const RealType inv_det = 1./det;
            data.jac[p] = sqrt(det);

            data.JxW[p] = data.jac[p]*qw[p];

            const RealType g11inv =  g22*inv_det;
            const RealType g12inv = -g12*inv_det;
            const RealType g21inv = -g21*inv_det;
            const RealType g22inv =  g11*inv_det;

            data.dxidx_map[p]  = g11inv*dx_dxi + g12inv*dx_deta;
            data.dxidy_map[p]  = g11inv*dy_dxi + g12inv*dy_deta;
            data.dxidz_map[p]  = g11inv*dz_dxi + g12inv*dz_deta;

            data.detadx_map[p] = g21inv*dx_dxi + g22inv*dx_deta;
            data.detady_map[p] = g21inv*dy_dxi + g22inv*dy_deta;
            data.detadz_map[p] = g21inv*dz_dxi + g22inv*dz_deta;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

            if (calculations.calculate_d2xyz)
              {
                // Compute inverse map second derivative values for
                // 2D-element-living-in-3D case.  We pursue a least-squares
                // solution approach for this "non-square" case, see JWP notes
                // for details.

                // A = [ x_{xi xi} x_{eta eta} ]
                //     [ y_{xi xi} y_{eta eta} ]
                //     [ z_{xi xi} z_{eta eta} ]
                DenseMatrix<RealType> A(3,2);
                A(0,0) = data.d2xyzdxi2_map[p](0);  A(0,1) = data.d2xyzdeta2_map[p](0);
                A(1,0) = data.d2xyzdxi2_map[p](1);  A(1,1) = data.d2xyzdeta2_map[p](1);
                A(2,0) = data.d2xyzdxi2_map[p](2);  A(2,1) = data.d2xyzdeta2_map[p](2);

                // J^T, the transpose of the Jacobian matrix
                DenseMatrix<RealType> JT(2,3);
                JT(0,0) = dx_dxi;   JT(0,1) = dy_dxi;   JT(0,2) = dz_dxi;
                JT(1,0) = dx_deta;  JT(1,1) = dy_deta;  JT(1,2) = dz_deta;

                // (J^T J)^(-1), this has already been computed for us above...
                DenseMatrix<RealType> JTJinv(2,2);
                JTJinv(0,0) = g11inv;  JTJinv(0,1) = g12inv;
                JTJinv(1,0) = g21inv;  JTJinv(1,1) = g22inv;

                // Some helper variables
                VectorValue<RealType>
                  dxi  (data.dxidx_map[p],   data.dxidy_map[p],   data.dxidz_map[p]),
                  deta (data.detadx_map[p],  data.detady_map[p],  data.detadz_map[p]);

                // To be filled in below
                DenseVector<RealType> tmp1(2);
                DenseVector<RealType> tmp2(3);
                DenseVector<RealType> tmp3(2);

                // For (s,t) in {(x,x), (x,y), (x,z), (y,y), (y,z), (z,z)}, compute the
                // vector of inverse map second derivatives [xi_{s t}, eta_{s t}]
                unsigned ctr=0;
                for (unsigned s=0; s<3; ++s)
                  for (unsigned t=s; t<3; ++t)
                    {
                      // Construct tmp1 = [xi_s*xi_t, eta_s*eta_t]
                      tmp1(0) = dxi(s)*dxi(t);
                      tmp1(1) = deta(s)*deta(t);

                      // Compute tmp2 = A * tmp1
                      A.vector_mult(tmp2, tmp1);

                      // Compute scalar value "alpha"
                      RealType alpha = dxi(s)*deta(t) + deta(s)*dxi(t);

                      // Compute tmp2 <- tmp2 + alpha * x_{xi eta}
                      for (unsigned i=0; i<3; ++i)
                        tmp2(i) += alpha*data.d2xyzdxideta_map[p](i);

                      // Compute tmp3 = J^T * tmp2
                      JT.vector_mult(tmp3, tmp2);

                      // Compute tmp1 = (J^T J)^(-1) * tmp3.  tmp1 is available for us to reuse.
                      JTJinv.vector_mult(tmp1, tmp3);

                      // Fill in appropriate entries, don't forget to multiply by -1!
                      data.d2xidxyz2_map[p][ctr]  = -tmp1(0);
                      data.d2etadxyz2_map[p][ctr] = -tmp1(1);

                      // Increment the counter
                      ctr++;
                    }
              }

#endif // LIBMESH_ENABLE_SECOND_DERIVATIVES

#endif // LIBMESH_DIM == 3
          }
        // done computing the map
        break;
      }



      //--------------------------------------------------------------------
      // 3D
    case 3:
      {
        //------------------------------------------------------------------
        // Compute the (x,y,z) values at the quadrature points,
        // the Jacobian at the quadrature point

        // Clear the entities that will be summed
        if (calculations.calculate_xyz)
          data.xyz[p].zero           ();
        if (calculations.calculate_dxyz)
          {
            data.dxyzdxi_map[p].zero   ();
            data.dxyzdeta_map[p].zero  ();
            data.dxyzdzeta_map[p].zero ();
          }
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
        if (calculations.calculate_d2xyz)
          {
            data.d2xyzdxi2_map[p].zero();
            data.d2xyzdxideta_map[p].zero();
            data.d2xyzdxidzeta_map[p].zero();
            data.d2xyzdeta2_map[p].zero();
            data.d2xyzdetadzeta_map[p].zero();
            data.d2xyzdzeta2_map[p].zero();
            // Inverse map second derivatives
            data.d2xidxyz2_map[p].assign(6, 0.);
            data.d2etadxyz2_map[p].assign(6, 0.);
            data.d2zetadxyz2_map[p].assign(6, 0.);
          }
#endif


        // compute (x,y,z) at the quadrature points,
        // dxdxi,   dydxi,   dzdxi,
        // dxdeta,  dydeta,  dzdeta,
        // dxdzeta, dydzeta, dzdzeta  all once
        for (auto i : index_range(elem_nodes)) // sum over the nodes
          {
            // Reference to the point, helps eliminate
            // excessive temporaries in the inner loop
            const auto & elem_point = node_point(elem_nodes[i]);

            if (calculations.calculate_xyz)
              data.xyz[p].add_scaled           (elem_point, phi_map[i][p]      );
            if (calculations.calculate_dxyz)
              {
                data.dxyzdxi_map[p].add_scaled   (elem_point, dphidxi_map[i][p]  );
                data.dxyzdeta_map[p].add_scaled  (elem_point, dphideta_map[i][p] );
                data.dxyzdzeta_map[p].add_scaled (elem_point, dphidzeta_map[i][p]);
              }
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
            if (calculations.calculate_d2xyz)
              {
                data.d2xyzdxi2_map[p].add_scaled      (elem_point,
                                                       d2phidxi2_map[i][p]);
                data.d2xyzdxideta_map[p].add_scaled   (elem_point,
                                                       d2phidxideta_map[i][p]);
                data.d2xyzdxidzeta_map[p].add_scaled  (elem_point,
                                                       d2phidxidzeta_map[i][p]);
                data.d2xyzdeta2_map[p].add_scaled     (elem_point,
                                                       d2phideta2_map[i][p]);
                data.d2xyzdetadzeta_map[p].add_scaled (elem_point,
                                                       d2phidetadzeta_map[i][p]);
                data.d2xyzdzeta2_map[p].add_scaled    (elem_point,
                                                       d2phidzeta2_map[i][p]);
              }
#endif
          }

        if (calculations.calculate_dxyz)
          {
            // compute the jacobian
            const RealType
              dx_dxi   = data.dxyzdxi_map[p](0),   dy_dxi   = data.dxyzdxi_map[p](1),   dz_dxi   = data.dxyzdxi_map[p](2),
              dx_deta  = data.dxyzdeta_map[p](0),  dy_deta  = data.dxyzdeta_map[p](1),  dz_deta  = data.dxyzdeta_map[p](2),
              dx_dzeta = data.dxyzdzeta_map[p](0), dy_dzeta = data.dxyzdzeta_map[p](1), dz_dzeta = data.dxyzdzeta_map[p](2);

            // Symbolically, the matrix determinant is
            //
            //         | dx/dxi   dy/dxi   dz/dxi   |
            // jac =   | dx/deta  dy/deta  dz/deta  |
            //         | dx/dzeta dy/dzeta dz/dzeta |
            //
            // jac = dx/dxi*(dy/deta*dz/dzeta - dz/deta*dy/dzeta) +
            //       dy/dxi*(dz/deta*dx/dzeta - dx/deta*dz/dzeta) +
            //       dz/dxi*(dx/deta*dy/dzeta - dy/deta*dx/dzeta)

            data.jac[p] = (dx_dxi*(dy_deta*dz_dzeta - dz_deta*dy_dzeta)  +
                           dy_dxi*(dz_deta*dx_dzeta - dx_deta*dz_dzeta)  +
                           dz_dxi*(dx_deta*dy_dzeta - dy_deta*dx_dzeta));

            check_for_degenerate_map(data.jac[p]);

            data.JxW[p] = data.jac[p]*qw[p];

            // Compute the shape function derivatives wrt x,y at the
            // quadrature points
            const RealType inv_jac  = 1./data.jac[p];

            data.dxidx_map[p]   = (dy_deta*dz_dzeta - dz_deta*dy_dzeta)*inv_jac;
            data.dxidy_map[p]   = (dz_deta*dx_dzeta - dx_deta*dz_dzeta)*inv_jac;
            data.dxidz_map[p]   = (dx_deta*dy_dzeta - dy_deta*dx_dzeta)*inv_jac;

            data.detadx_map[p]  = (dz_dxi*dy_dzeta  - dy_dxi*dz_dzeta )*inv_jac;
            data.detady_map[p]  = (dx_dxi*dz_dzeta  - dz_dxi*dx_dzeta )*inv_jac;
            data.detadz_map[p]  = (dy_dxi*dx_dzeta  - dx_dxi*dy_dzeta )*inv_jac;

            data.dzetadx_map[p] = (dy_dxi*dz_deta   - dz_dxi*dy_deta  )*inv_jac;
            data.dzetady_map[p] = (dz_dxi*dx_deta   - dx_dxi*dz_deta  )*inv_jac;
            data.dzetadz_map[p] = (dx_dxi*dy_deta   - dy_dxi*dx_deta  )*inv_jac;
          }

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
        if (compute_second_derivatives)
          this->compute_inverse_map_second_derivs(p, data);
#endif
        // done computing the map
        break;
      }

    default:
      libmesh_error_msg("Invalid dim = " << dim);
    }
}



template <typename MapData>
void FEMap::compute_inverse_map_second_derivs(unsigned p, MapData & data) const
{
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
  // The scalar type of the map, Real for an FEMap
  typedef typename decltype(data.JxW)::value_type RealType;

  // Only certain second derivatives are valid depending on the
  // dimension...
  std::set<unsigned> valid_indices;

  // Construct J^{-1}, A, and B matrices (see JWP's notes for details)
  // for cases in which the element dimension matches LIBMESH_DIM.
#if LIBMESH_DIM==1
  TensorValue<RealType>
    Jinv(data.dxidx_map[p],  0.,  0.,
         0.,                 0.,  0.,
         0.,                 0.,  0.),

    A(data.d2xyzdxi2_map[p](0), 0., 0.,
      0.,                       0., 0.,
      0.,                       0., 0.),

    B(0., 0., 0.,
      0., 0., 0.,
      0., 0., 0.);

  VectorValue<RealType>
    dxi  (data.dxidx_map[p], 0., 0.),
    deta (0.,                0., 0.),
    dzeta(0.,                0., 0.);

  // In 1D, we have only the xx second derivative
  valid_indices.insert(0);

#elif LIBMESH_DIM==2
  TensorValue<RealType>
    Jinv(data.dxidx_map[p],  data.dxidy_map[p],  0.,
         data.detadx_map[p], data.detady_map[p], 0.,
         0.,                 0.,                 0.),

    A(data.d2xyzdxi2_map[p](0), data.d2xyzdeta2_map[p](0), 0.,
      data.d2xyzdxi2_map[p](1), data.d2xyzdeta2_map[p](1), 0.,
      0.,                       0.,                        0.),

    B(data.d2xyzdxideta_map[p](0), 0., 0.,
      data.d2xyzdxideta_map[p](1), 0., 0.,
      0.,                          0., 0.);

  VectorValue<RealType>
    dxi  (data.dxidx_map[p],  data.dxidy_map[p],  0.),
    deta (data.detadx_map[p], data.detady_map[p], 0.),
    dzeta(0.,                 0.,                 0.);

  // In 2D, we have xx, xy, and yy second derivatives
  const unsigned tmp[3] = {0,1,3};
  valid_indices.insert(tmp, tmp+3);

#elif LIBMESH_DIM==3
  TensorValue<RealType>
    Jinv(data.dxidx_map[p],   data.dxidy_map[p],   data.dxidz_map[p],
         data.detadx_map[p],  data.detady_map[p],  data.detadz_map[p],
         data.dzetadx_map[p], data.dzetady_map[p], data.dzetadz_map[p]),

    A(data.d2xyzdxi2_map[p](0), data.d2xyzdeta2_map[p](0), data.d2xyzdzeta2_map[p](0),
      data.d2xyzdxi2_map[p](1), data.d2xyzdeta2_map[p](1), data.d2xyzdzeta2_map[p](1),
      data.d2xyzdxi2_map[p](2), data.d2xyzdeta2_map[p](2), data.d2xyzdzeta2_map[p](2)),

    B(data.d2xyzdxideta_map[p](0), data.d2xyzdxidzeta_map[p](0), data.d2xyzdetadzeta_map[p](0),
      data.d2xyzdxideta_map[p](1), data.d2xyzdxidzeta_map[p](1), data.d2xyzdetadzeta_map[p](1),
      data.d2xyzdxideta_map[p](2), data.d2xyzdxidzeta_map[p](2), data.d2xyzdetadzeta_map[p](2));

  VectorValue<RealType>
    dxi  (data.dxidx_map[p],   data.dxidy_map[p],   data.dxidz_map[p]),
    deta (data.detadx_map[p],  data.detady_map[p],  data.detadz_map[p]),
    dzeta(data.dzetadx_map[p], data.dzetady_map[p], data.dzetadz_map[p]);

  // In 3D, we have xx, xy, xz, yy, yz, and zz second derivatives
  const unsigned tmp[6] = {0,1,2,3,4,5};
  valid_indices.insert(tmp, tmp+6);

#endif

  // For (s,t) in {(x,x), (x,y), (x,z), (y,y), (y,z), (z,z)}, compute the
  // vector of inverse map second derivatives [xi_{s t}, eta_{s t}, zeta_{s t}]
  unsigned ctr=0;
  for (unsigned s=0; s<3; ++s)
    for (unsigned t=s; t<3; ++t)
      {
        if (valid_indices.count(ctr))
          {
            VectorValue<RealType>
              v1(dxi(s)*dxi(t),
                 deta(s)*deta(t),
                 dzeta(s)*dzeta(t)),

              v2(dxi(s)*deta(t) + deta(s)*dxi(t),
                 dxi(s)*dzeta(t) + dzeta(s)*dxi(t),
                 deta(s)*dzeta(t) + dzeta(s)*deta(t));

            // Compute the inverse map second derivatives
            VectorValue<RealType> v3 = -Jinv*(A*v1 + B*v2);

            // Store them in the appropriate locations in the class data structures
            data.d2xidxyz2_map[p][ctr] = v3(0);

            if (LIBMESH_DIM > 1)
              data.d2etadxyz2_map[p][ctr] = v3(1);

            if (LIBMESH_DIM > 2)
              data.d2zetadxyz2_map[p][ctr] = v3(2);
          }

        // Increment the counter
        ctr++;
      }
#else
   // to avoid compiler warnings:
   libmesh_ignore(p, data);
#endif // LIBMESH_ENABLE_SECOND_DERIVATIVES
}



template <typename RealType, typename NodeContainer, typename MapData>
void FEMap::compute_face_map(int dim,
                             const std::vector<Real> & qw,
                             const Elem * side,
                             const NodeContainer & side_nodes,
                             const std::vector<VectorValue<RealType>> & parent_dxyzdxi,
                             const std::vector<VectorValue<RealType>> & parent_dxyzdeta,
                             const FEMapCalculations & calculations,
                             MapData & data) const
{
  // Parent map derivatives of another scalar type, e.g. Real ones for a
  // DualNumber map, would silently drop their part of the normals
  static_assert(std::is_same<RealType, typename decltype(data.JxW)::value_type>::value,
                "The parent map derivatives must have the scalar type of the map");

  using std::sqrt;

  libmesh_assert(side);

  // The number of quadrature points.
  const unsigned int n_qp = cast_int<unsigned int>(qw.size());

  const FEFamily mapping_family = FEMap::map_fe_type(*side);
  const Order    mapping_order     (side->default_order());
  const FEType map_fe_type(mapping_order, mapping_family);

  // Do not use the p_level(), if any, that is inherited by the side.
  const unsigned int n_mapping_shape_functions =
    FEInterface::n_shape_functions(map_fe_type, /*extra_order=*/0, side);

  switch (dim)
    {
    case 1:
      {
        // A 1D finite element, potentially in 2D or 3D space.
        // This means the boundary is a "0D finite element", a
        // NODEELEM.

        // Resize the vectors to hold data at the quadrature points
        {
          if (calculations.calculate_xyz)
            data.xyz.resize(n_qp);
          if (calculations.calculate_dxyz)
            data.normals.resize(n_qp);

          if (calculations.calculate_dxyz)
            data.JxW.resize(n_qp);
        }

        // If we have no quadrature points, there's nothing else to do
        if (!n_qp)
          break;

        // We need to look back at the full edge to figure out the normal
        // vector, which points away from the rest of the edge
        const Elem * elem = side->interior_parent();
        libmesh_assert (elem);
        const bool at_first_node = (side->node_id(0) == elem->node_id(0));
        if (calculations.calculate_dxyz)
          {
            libmesh_assert_equal_to (parent_dxyzdxi.size(), n_qp);
            if (!at_first_node)
              libmesh_assert_equal_to (side->node_id(0),
                                       elem->node_id(1));
          }

        // Calculate x at the point
        if (calculations.calculate_xyz)
          libmesh_assert_equal_to (psi_map.size(), 1);
        // In the unlikely event we have multiple quadrature
        // points, they'll be in the same place, with the same
        // parent map derivative
        for (unsigned int p=0; p<n_qp; p++)
          {
            if (calculations.calculate_xyz)
              {
                data.xyz[p].zero();
                data.xyz[p].add_scaled          (node_point(side_nodes[0]), psi_map[0][p]);
              }
            if (calculations.calculate_dxyz)
              {
                data.normals[p] = at_first_node ?
                  -parent_dxyzdxi[p].unit() : parent_dxyzdxi[p].unit();
                data.JxW[p] = 1.0*qw[p];
              }
          }

        // done computing the map
        break;
      }

    case 2:
      {
        // A 2D finite element living in either 2D or 3D space.
        // This means the boundary is a 1D finite element, i.e.
        // and EDGE2 or EDGE3.
        // Resize the vectors to hold data at the quadrature points
        {
          if (calculations.calculate_xyz)
            data.xyz.resize(n_qp);
          if (calculations.calculate_dxyz)
            {
              data.dxyzdxi_map.resize(n_qp);
              data.tangents.resize(n_qp);
              data.normals.resize(n_qp);

              data.JxW.resize(n_qp);
            }

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
          if (calculations.calculate_d2xyz)
            {
              data.d2xyzdxi2_map.resize(n_qp);
              data.curvatures.resize(n_qp);
            }
#endif
        }

        // Clear the entities that will be summed
        // Compute the tangent & normal at the quadrature point
        for (unsigned int p=0; p<n_qp; p++)
          {
            if (calculations.calculate_xyz)
              data.xyz[p].zero();
            if (calculations.calculate_dxyz)
              {
                data.tangents[p].resize(LIBMESH_DIM-1); // 1 Tangent in 2D, 2 in 3D
                data.dxyzdxi_map[p].zero();
              }
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
            if (calculations.calculate_d2xyz)
              data.d2xyzdxi2_map[p].zero();
#endif
          }

        // compute x, dxdxi at the quadrature points
        for (unsigned int i=0; i<n_mapping_shape_functions; i++) // sum over the nodes
          {
            const auto & side_point = node_point(side_nodes[i]);

            for (unsigned int p=0; p<n_qp; p++) // for each quadrature point...
              {
                if (calculations.calculate_xyz)
                  data.xyz[p].add_scaled          (side_point, psi_map[i][p]);
                if (calculations.calculate_dxyz)
                  data.dxyzdxi_map[p].add_scaled  (side_point, dpsidxi_map[i][p]);
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
                if (calculations.calculate_d2xyz)
                  data.d2xyzdxi2_map[p].add_scaled(side_point, d2psidxi2_map[i][p]);
#endif
              }
          }

        // Compute the tangent & normal at the quadrature point
        if (calculations.calculate_dxyz)
          {
#if LIBMESH_DIM == 3
            libmesh_assert_equal_to (parent_dxyzdxi.size(), n_qp);
            libmesh_assert_equal_to (parent_dxyzdeta.size(), n_qp);
#else
            libmesh_ignore(parent_dxyzdeta);
#endif
            for (unsigned int p=0; p<n_qp; p++)
              {
                // The first tangent comes from just the edge's Jacobian
                data.tangents[p][0] = data.dxyzdxi_map[p].unit();

#if LIBMESH_DIM == 2
                // For a 2D element living in 2D, the normal is given directly
                // from the entries in the edge Jacobian.
                data.normals[p] = (VectorValue<RealType>(data.dxyzdxi_map[p](1), -data.dxyzdxi_map[p](0), 0.)).unit();

#elif LIBMESH_DIM == 3
                // For a 2D element living in 3D, there is a second tangent.
                // For the second tangent, we need to refer to the full
                // element's (not just the edge's) Jacobian.
                const VectorValue<RealType> & dx_dxi = parent_dxyzdxi[p];
                const VectorValue<RealType> & dx_deta = parent_dxyzdeta[p];

                // The second tangent vector is formed by crossing these vectors.
                data.tangents[p][1] = dx_dxi.cross(dx_deta).unit();

                // Finally, the normal in this case is given by crossing these
                // two tangents.
                data.normals[p] = data.tangents[p][0].cross(data.tangents[p][1]).unit();
#endif


#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
                // The curvature is computed via the familiar Frenet formula:
                // curvature = [d^2(x) / d (xi)^2] dot [normal]
                // For a reference, see:
                // F.S. Merritt, Mathematics Manual, 1962, McGraw-Hill, p. 310
                //
                // Note: The sign convention here is different from the
                // 3D case.  Concave-upward curves (smiles) have a positive
                // curvature.  Concave-downward curves (frowns) have a
                // negative curvature.  Be sure to take that into account!
                if (calculations.calculate_d2xyz)
                  {
                    const RealType numerator   = data.d2xyzdxi2_map[p] * data.normals[p];
                    const RealType denominator = data.dxyzdxi_map[p].norm_sq();
                    libmesh_assert_not_equal_to (denominator, 0);
                    data.curvatures[p] = numerator / denominator;
                  }
#endif
              }

            // compute the jacobian at the quadrature points
            for (unsigned int p=0; p<n_qp; p++)
              {
                const RealType the_jac = data.dxyzdxi_map[p].norm();

                libmesh_assert_greater (the_jac, RealType(0));

                data.JxW[p] = the_jac*qw[p];
              }
          }

        // done computing the map
        break;
      }



    case 3:
      {
        // A 3D finite element living in 3D space.
        // Resize the vectors to hold data at the quadrature points
        {
          if (calculations.calculate_xyz)
            data.xyz.resize(n_qp);
          if (calculations.calculate_dxyz)
            {
              data.dxyzdxi_map.resize(n_qp);
              data.dxyzdeta_map.resize(n_qp);
              data.tangents.resize(n_qp);
              data.normals.resize(n_qp);
              data.JxW.resize(n_qp);
            }
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
          if (calculations.calculate_d2xyz)
            {
              data.d2xyzdxi2_map.resize(n_qp);
              data.d2xyzdxideta_map.resize(n_qp);
              data.d2xyzdeta2_map.resize(n_qp);
              data.curvatures.resize(n_qp);
            }
#endif
        }

        // Clear the entities that will be summed
        for (unsigned int p=0; p<n_qp; p++)
          {
            if (calculations.calculate_xyz)
              data.xyz[p].zero();
            if (calculations.calculate_dxyz)
              {
                data.tangents[p].resize(LIBMESH_DIM-1); // 1 Tangent in 2D, 2 in 3D
                data.dxyzdxi_map[p].zero();
                data.dxyzdeta_map[p].zero();
              }
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
            if (calculations.calculate_d2xyz)
              {
                data.d2xyzdxi2_map[p].zero();
                data.d2xyzdxideta_map[p].zero();
                data.d2xyzdeta2_map[p].zero();
              }
#endif
          }

        // compute x, dxdxi at the quadrature points
        for (unsigned int i=0; i<n_mapping_shape_functions; i++) // sum over the nodes
          {
            const auto & side_point = node_point(side_nodes[i]);

            for (unsigned int p=0; p<n_qp; p++) // for each quadrature point...
              {
                if (calculations.calculate_xyz)
                  data.xyz[p].add_scaled         (side_point, psi_map[i][p]);
                if (calculations.calculate_dxyz)
                  {
                    data.dxyzdxi_map[p].add_scaled (side_point, dpsidxi_map[i][p]);
                    data.dxyzdeta_map[p].add_scaled(side_point, dpsideta_map[i][p]);
                  }
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
                if (calculations.calculate_d2xyz)
                  {
                    data.d2xyzdxi2_map[p].add_scaled   (side_point, d2psidxi2_map[i][p]);
                    data.d2xyzdxideta_map[p].add_scaled(side_point, d2psidxideta_map[i][p]);
                    data.d2xyzdeta2_map[p].add_scaled  (side_point, d2psideta2_map[i][p]);
                  }
#endif
              }
          }

        // Compute the tangents, normal, and curvature at the quadrature point
        if (calculations.calculate_dxyz)
          {
            for (unsigned int p=0; p<n_qp; p++)
              {
                const VectorValue<RealType> n  = data.dxyzdxi_map[p].cross(data.dxyzdeta_map[p]);
                data.normals[p]     = n.unit();
                data.tangents[p][0] = data.dxyzdxi_map[p].unit();
                data.tangents[p][1] = n.cross(data.dxyzdxi_map[p]).unit();

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
                if (calculations.calculate_d2xyz)
                  {
                    // Compute curvature using the typical nomenclature
                    // of the first and second fundamental forms.
                    // For reference, see:
                    // 1) http://mathworld.wolfram.com/MeanCurvature.html
                    //    (note -- they are using inward normal)
                    // 2) F.S. Merritt, Mathematics Manual, 1962, McGraw-Hill
                    const RealType L  = -data.d2xyzdxi2_map[p]    * data.normals[p];
                    const RealType M  = -data.d2xyzdxideta_map[p] * data.normals[p];
                    const RealType N  = -data.d2xyzdeta2_map[p]   * data.normals[p];
                    const RealType E  =  data.dxyzdxi_map[p].norm_sq();
                    const RealType F  =  data.dxyzdxi_map[p]      * data.dxyzdeta_map[p];
                    const RealType G  =  data.dxyzdeta_map[p].norm_sq();

                    const RealType numerator   = E*N -2.*F*M + G*L;
                    const RealType denominator = E*G - F*F;
                    libmesh_assert_not_equal_to (denominator, 0.);
                    data.curvatures[p] = 0.5*numerator/denominator;
                  }
#endif
              }

            // compute the jacobian at the quadrature points, see
            // http://sp81.msi.umn.edu:999/fluent/fidap/help/theory/thtoc.htm
            for (unsigned int p=0; p<n_qp; p++)
              {
                const auto & dxyzdxi = data.dxyzdxi_map[p];
                const auto & dxyzdeta = data.dxyzdeta_map[p];

                const RealType g11 = (dxyzdxi(0)*dxyzdxi(0) +
                                      dxyzdxi(1)*dxyzdxi(1) +
                                      dxyzdxi(2)*dxyzdxi(2));

                const RealType g12 = (dxyzdxi(0)*dxyzdeta(0) +
                                      dxyzdxi(1)*dxyzdeta(1) +
                                      dxyzdxi(2)*dxyzdeta(2));

                const RealType g21 = g12;

                const RealType g22 = (dxyzdeta(0)*dxyzdeta(0) +
                                      dxyzdeta(1)*dxyzdeta(1) +
                                      dxyzdeta(2)*dxyzdeta(2));


                const RealType the_jac = sqrt(g11*g22 - g12*g21);

                libmesh_assert_greater (the_jac, RealType(0));

                data.JxW[p] = the_jac*qw[p];
              }
          }

        // done computing the map
        break;
      }


    default:
      libmesh_error_msg("Invalid dimension dim = " << dim);
    }
}

} // namespace libMesh

#endif // LIBMESH_FE_MAP_IMPL_H
