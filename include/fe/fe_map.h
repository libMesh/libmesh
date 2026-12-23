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



#ifndef LIBMESH_FE_MAP_H
#define LIBMESH_FE_MAP_H

// libMesh includes
#include "libmesh/reference_counted_object.h"
#include "libmesh/point.h"
#include "libmesh/vector_value.h"
#include "libmesh/fe_type.h"

// C++ includes
#include <memory>

namespace libMesh
{

// forward declarations
class Elem;
class Node;

/**
 * What the FEMap::compute_single_point_map() and
 * FEMap::compute_face_map() overloads that take the storage for their
 * results compute.
 *
 * \brief Selects the finite element mapping data to compute.
 */
struct FEMapCalculations
{
  /**
   * Whether to compute xyz.
   */
  bool calculate_xyz = false;

  /**
   * Whether to compute the map derivatives, jac, JxW, the inverse map,
   * and on faces the tangents and normals.
   */
  bool calculate_dxyz = false;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
  /**
   * Whether to compute the second derivatives of the map and of the
   * inverse map, and on faces the curvatures.  Requires calculate_dxyz.
   */
  bool calculate_d2xyz = false;
#endif
};



/**
 * The mapping data that FEMap computes at the quadrature points, for a
 * scalar type \p RealType that need not be Real, e.g. an automatic
 * differentiation type carrying derivatives with respect to the mapping
 * node positions.  The members mirror the FEMap members of the same
 * names.
 *
 * \brief Finite element mapping data at quadrature points for a generic scalar type.
 */
template <typename RealType>
struct FEMapData
{
  /**
   * The spatial locations of the quadrature points.
   */
  std::vector<VectorValue<RealType>> xyz;

  /**
   * The derivatives of the spatial locations with respect to the
   * reference coordinates.
   */
  std::vector<VectorValue<RealType>> dxyzdxi_map;
  std::vector<VectorValue<RealType>> dxyzdeta_map;
  std::vector<VectorValue<RealType>> dxyzdzeta_map;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
  /**
   * The second derivatives of the spatial locations with respect to the
   * reference coordinates.
   */
  std::vector<VectorValue<RealType>> d2xyzdxi2_map;
  std::vector<VectorValue<RealType>> d2xyzdxideta_map;
  std::vector<VectorValue<RealType>> d2xyzdeta2_map;
  std::vector<VectorValue<RealType>> d2xyzdxidzeta_map;
  std::vector<VectorValue<RealType>> d2xyzdetadzeta_map;
  std::vector<VectorValue<RealType>> d2xyzdzeta2_map;
#endif

  /**
   * The inverse map: the derivatives of the reference coordinates with
   * respect to the spatial coordinates.
   */
  std::vector<RealType> dxidx_map;
  std::vector<RealType> dxidy_map;
  std::vector<RealType> dxidz_map;
  std::vector<RealType> detadx_map;
  std::vector<RealType> detady_map;
  std::vector<RealType> detadz_map;
  std::vector<RealType> dzetadx_map;
  std::vector<RealType> dzetady_map;
  std::vector<RealType> dzetadz_map;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
  /**
   * The second derivatives of the reference coordinates with respect to
   * the spatial coordinates, ordered xx, xy, xz, yy, yz, zz.
   */
  std::vector<std::vector<RealType>> d2xidxyz2_map;
  std::vector<std::vector<RealType>> d2etadxyz2_map;
  std::vector<std::vector<RealType>> d2zetadxyz2_map;
#endif

  /**
   * The tangent vectors on faces.
   */
  std::vector<std::vector<VectorValue<RealType>>> tangents;

  /**
   * The outward pointing normal vectors on faces.
   */
  std::vector<VectorValue<RealType>> normals;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
  /**
   * The curvatures of faces.
   */
  std::vector<RealType> curvatures;
#endif

  /**
   * The Jacobian of the map.
   */
  std::vector<RealType> jac;

  /**
   * The Jacobian times the quadrature weight.
   */
  std::vector<RealType> JxW;
};

/**
 * Class contained in FE that encapsulates mapping (i.e. from physical
 * space to reference space and vice-versa) quantities and operations.
 *
 * \author Paul Bauman
 * \date 2012
 * \brief Computes finite element mapping function values, gradients, etc.
 */
class FEMap
{
public:

  FEMap(Real jtol = 0);
  virtual ~FEMap() = default;

  static std::unique_ptr<FEMap> build(FEType fe_type);

  static FEFamily map_fe_type(const Elem & elem);

  template<unsigned int Dim>
  void init_reference_to_physical_map(const std::vector<Point> & qp,
                                      const Elem * elem);

  // Non-templated version for runtime selection
  void init_reference_to_physical_map(unsigned int dim,
                                      const std::vector<Point> & qp,
                                      const Elem * elem);

  /**
   * Compute the jacobian and some other additional data fields at the
   * single point with index p.  Takes the integration weights as
   * input, along with a pointer to the element and a list of points
   * that contribute to the element.  Also takes a boolean flag
   * telling whether second derivatives should actually be computed.
   */
  void compute_single_point_map(const unsigned int dim,
                                const std::vector<Real> & qw,
                                const Elem * elem,
                                unsigned int p,
                                const std::vector<const Node *> & elem_nodes,
                                bool compute_second_derivatives);

  /**
   * Same as the compute_single_point_map() above, but with the mapping
   * nodes at the positions \p elem_nodes and with the results stored in
   * \p data, so that the map can be computed with a scalar type other
   * than Real, e.g. one carrying derivatives with respect to the node
   * positions.  The mapping shape functions and jacobian_tolerance are
   * those of this object, which must have been initialized at the
   * points of \p qw.
   *
   * \p elem_nodes holds, in the order of the mapping shape functions,
   * either Node pointers or points of the scalar type of \p data.
   * \p data is an FEMapData, or an FEMap for the Real map; its vectors
   * must already hold point \p p.  \p calculations selects what is
   * computed.
   *
   * Defined in fe_map_impl.h.  The library instantiates it for a
   * std::vector of Node pointers and an FEMap or FEMapData<Real>; other
   * instantiations need fe_map_impl.h.
   */
  template <typename NodeContainer, typename MapData>
  void compute_single_point_map(const unsigned int dim,
                                const std::vector<Real> & qw,
                                const Elem * elem,
                                unsigned int p,
                                const NodeContainer & elem_nodes,
                                bool compute_second_derivatives,
                                const FEMapCalculations & calculations,
                                MapData & data) const;

  /**
   * Compute the jacobian and some other additional
   * data fields. Takes the integration weights
   * as input, along with a pointer to the element.
   * The element is assumed to have a constant Jacobian
   */
  virtual void compute_affine_map(const unsigned int dim,
                                  const std::vector<Real> & qw,
                                  const Elem * elem);

  /**
   * Assign a fake jacobian and some other additional data fields.
   * Takes the integration weights as input.  For use on non-element
   * evaluations.
   */
  virtual void compute_null_map(const unsigned int dim,
                                const std::vector<Real> & qw);


  /**
   * Compute the jacobian and some other additional
   * data fields. Takes the integration weights
   * as input, along with a pointer to the element.
   * Also takes a boolean parameter indicating whether second
   * derivatives need to be calculated, allowing us to potentially
   * skip unnecessary, expensive computations.
   */
  virtual void compute_map(const unsigned int dim,
                           const std::vector<Real> & qw,
                           const Elem * elem,
                           bool calculate_d2phi);

  /**
   * Same as compute_map, but for a side.  Useful for boundary integration.
   */
  virtual void compute_face_map(int dim,
                                const std::vector<Real> & qw,
                                const Elem * side);

  /**
   * Same as the compute_face_map() above, but with the mapping nodes of
   * \p side at the positions \p side_nodes and with the results stored
   * in \p data, as in the compute_single_point_map() that takes an
   * FEMapData.  The vectors of \p data are resized here.
   *
   * The normals on sides of 1D elements, and of 2D elements in 3D
   * space, come from the map of the interior parent of \p side, whose
   * derivatives with respect to the parent's reference coordinates at
   * the points of \p qw are \p parent_dxyzdxi and, on sides of 2D
   * elements, \p parent_dxyzdeta, one entry per point.  All points on
   * the side of a 1D element are at its node, so their entries are the
   * same derivative there.  Both vectors are unused, and may be empty,
   * in the other cases and when \p calculations does not request the
   * map derivatives.  RealType, the scalar type of these derivatives, must be
   * that of \p data.
   *
   * Defined in fe_map_impl.h.  The library instantiates it for Real
   * derivatives, the Node pointers of Elem::get_nodes() and an FEMap or
   * FEMapData<Real>; other instantiations need fe_map_impl.h.
   */
  template <typename RealType, typename NodeContainer, typename MapData>
  void compute_face_map(int dim,
                        const std::vector<Real> & qw,
                        const Elem * side,
                        const NodeContainer & side_nodes,
                        const std::vector<VectorValue<RealType>> & parent_dxyzdxi,
                        const std::vector<VectorValue<RealType>> & parent_dxyzdeta,
                        const FEMapCalculations & calculations,
                        MapData & data) const;

  /**
   * Same as before, but for an edge.  Useful for some projections.
   */
  void compute_edge_map(int dim,
                        const std::vector<Real> & qw,
                        const Elem * side);

  /**
   * Initializes the reference to physical element map for a side.
   * This is used for boundary integration.
   */
  template<unsigned int Dim>
  void init_face_shape_functions(const std::vector<Point> & qp,
                                 const Elem * side);

  /**
   * Same as before, but for an edge. This is used for some projection
   * operators.
   */
  template<unsigned int Dim>
  void init_edge_shape_functions(const std::vector<Point> & qp,
                                 const Elem * edge);

  /**
   * \returns The location (in physical space) of the point
   * \p p located on the reference element.
   */
  static Point map (const unsigned int dim,
                    const Elem * elem,
                    const Point & reference_point);

  /**
   * \returns component \p j of d(xyz)/d(xi eta zeta) (in physical
   * space) of the point \p p located on the reference element.
   */
  static Point map_deriv (const unsigned int dim,
                          const Elem * elem,
                          const unsigned int j,
                          const Point & reference_point);

  /**
   * \returns The location (on the reference element) of the
   * point \p p located in physical space.  This function requires
   * inverting the (possibly nonlinear) transformation map, so
   * it is not trivial. The optional parameter \p tolerance defines
   * how close is "good enough."  The map inversion iteration
   * computes the sequence \f$ \{ p_n \} \f$, and the iteration is
   * terminated when \f$ \|p - p_n\| < \mbox{\texttt{tolerance}} \f$
   *
   * When secure == true, the following checks are enabled:
   *
   * In DEBUG mode only:
   * .) dim==1,2: throw an error if det(J) <= 0 for any Newton iteration.
   * .) Print warning for every iteration beyond max_cnt in which the Newton scheme has not converged.
   *
   * In !DEBUG mode only:
   * .) Print a _single_ warning (1 warning for the entire simulation)
   *    if the Newton scheme ever requires more than max_cnt iterations.
   *
   * In both DEBUG and !DEBUG modes:
   * .) dim==3: Throw an exception for singular Jacobian.
   * .) Throw an error if the Newton iteration has not converged in 2*max_cnt iterations.
   *
   * In addition to the checks above, the "extra_checks" parameter can
   * be used to turn on some additional tests. In particular, when
   * extra_checks == true *and* compiled in DEBUG mode:
   * .) Print a warning if p != map(inverse_map(p)) to within tolerance.
   * .) Print a warning if the inverse-mapped point is not on the reference element to within tolerance.
   */
  static Point inverse_map (const unsigned int dim,
                            const Elem * elem,
                            const Point & p,
                            const Real tolerance = TOLERANCE,
                            const bool secure = true,
                            const bool extra_checks = true);

  /**
   * Takes a number points in physical space (in the \p
   * physical_points vector) and finds their location on the reference
   * element for the input element \p elem.  The values on the
   * reference element are returned in the vector \p
   * reference_points. The other parameters have the same meaning
   * as the single Point version of inverse_map() above.
   */
  static void inverse_map (unsigned int dim,
                           const Elem * elem,
                           const std::vector<Point> & physical_points,
                           std::vector<Point> &       reference_points,
                           const Real tolerance = TOLERANCE,
                           const bool secure = true,
                           const bool extra_checks = true);

  /**
   * \returns The \p xyz spatial locations of the quadrature
   * points on the element.
   */
  const std::vector<Point> & get_xyz() const
  { libmesh_assert(!calculations_started || calculate_xyz);
    calculate_xyz = true; return xyz; }

  /**
   * \returns The element Jacobian for each quadrature point.
   */
  const std::vector<Real> & get_jacobian() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return jac; }

  /**
   * \returns The element Jacobian times the quadrature weight for
   * each quadrature point.
   */
  const std::vector<Real> & get_JxW() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return JxW; }

  /**
   * \returns The element tangents in xi-direction at the quadrature
   * points.
   */
  const std::vector<RealGradient> & get_dxyzdxi() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dxyzdxi_map; }

  /**
   * \returns The element tangents in eta-direction at the quadrature
   * points.
   */
  const std::vector<RealGradient> & get_dxyzdeta() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dxyzdeta_map; }

  /**
   * \returns The element tangents in zeta-direction at the quadrature
   * points.
   */
  const std::vector<RealGradient> & get_dxyzdzeta() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dxyzdzeta_map; }

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

  /**
   * \returns The second partial derivatives in xi.
   */
  const std::vector<RealGradient> & get_d2xyzdxi2() const
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2xyzdxi2_map; }

  /**
   * \returns The second partial derivatives in eta.
   */
  const std::vector<RealGradient> & get_d2xyzdeta2() const
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2xyzdeta2_map; }

  /**
   * \returns The second partial derivatives in zeta.
   */
  const std::vector<RealGradient> & get_d2xyzdzeta2() const
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2xyzdzeta2_map; }

  /**
   * \returns The second partial derivatives in xi-eta.
   */
  const std::vector<RealGradient> & get_d2xyzdxideta() const
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2xyzdxideta_map; }

  /**
   * \returns The second partial derivatives in xi-zeta.
   */
  const std::vector<RealGradient> & get_d2xyzdxidzeta() const
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2xyzdxidzeta_map; }

  /**
   * \returns The second partial derivatives in eta-zeta.
   */
  const std::vector<RealGradient> & get_d2xyzdetadzeta() const
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2xyzdetadzeta_map; }

#endif

  /**
   * \returns The dxi/dx entry in the transformation
   * matrix from physical to local coordinates.
   */
  const std::vector<Real> & get_dxidx() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dxidx_map; }

  /**
   * \returns The dxi/dy entry in the transformation
   * matrix from physical to local coordinates.
   */
  const std::vector<Real> & get_dxidy() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dxidy_map; }

  /**
   * \returns The dxi/dz entry in the transformation
   * matrix from physical to local coordinates.
   */
  const std::vector<Real> & get_dxidz() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dxidz_map; }

  /**
   * \returns The deta/dx entry in the transformation
   * matrix from physical to local coordinates.
   */
  const std::vector<Real> & get_detadx() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return detadx_map; }

  /**
   * \returns The deta/dy entry in the transformation
   * matrix from physical to local coordinates.
   */
  const std::vector<Real> & get_detady() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return detady_map; }

  /**
   * \returns The deta/dz entry in the transformation
   * matrix from physical to local coordinates.
   */
  const std::vector<Real> & get_detadz() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return detadz_map; }

  /**
   * \returns The dzeta/dx entry in the transformation
   * matrix from physical to local coordinates.
   */
  const std::vector<Real> & get_dzetadx() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dzetadx_map; }

  /**
   * \returns The dzeta/dy entry in the transformation
   * matrix from physical to local coordinates.
   */
  const std::vector<Real> & get_dzetady() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dzetady_map; }

  /**
   * \returns The dzeta/dz entry in the transformation
   * matrix from physical to local coordinates.
   */
  const std::vector<Real> & get_dzetadz() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dzetadz_map; }

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
  /**
   * Second derivatives of "xi" reference coordinate wrt physical coordinates.
   */
  const std::vector<std::vector<Real>> & get_d2xidxyz2() const
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2xidxyz2_map; }

  /**
   * Second derivatives of "eta" reference coordinate wrt physical coordinates.
   */
  const std::vector<std::vector<Real>> & get_d2etadxyz2() const
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2etadxyz2_map; }

  /**
   * Second derivatives of "zeta" reference coordinate wrt physical coordinates.
   */
  const std::vector<std::vector<Real>> & get_d2zetadxyz2() const
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2zetadxyz2_map; }
#endif

  /**
   * \returns The reference to physical map for the side/edge
   */
  const std::vector<std::vector<Real>> & get_psi() const
  { return psi_map; }

  /**
   * \returns The reference to physical map for the element
   */
  const std::vector<std::vector<Real>> & get_phi_map() const
  { libmesh_assert(!calculations_started || calculate_xyz);
    calculate_xyz = true; return phi_map; }

  /**
   * \returns The reference to physical map derivative
   */
  const std::vector<std::vector<Real>> & get_dphidxi_map() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dphidxi_map; }

  /**
   * \returns The reference to physical map derivative
   */
  const std::vector<std::vector<Real>> & get_dphideta_map() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dphideta_map; }

  /**
   * \returns The reference to physical map derivative
   */
  const std::vector<std::vector<Real>> & get_dphidzeta_map() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dphidzeta_map; }

  /**
   * \returns The tangent vectors for face integration.
   */
  const std::vector<std::vector<Point>> & get_tangents() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return tangents; }

  /**
   * \returns The outward pointing normal vectors for face integration.
   */
  const std::vector<Point> & get_normals() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return normals; }

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

  /**
   * \returns The curvatures for use in face integration.
   */
  const std::vector<Real> & get_curvatures() const
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return curvatures;}

#endif

  /**
   * Prints the Jacobian times the weight for each quadrature point.
   */
  void print_JxW(std::ostream & os) const;

  /**
   * Prints the spatial location of each quadrature point
   * (on the physical element).
   */
  void print_xyz(std::ostream & os) const;

  /* FIXME: PB: The public functions below break encapsulation! I'm not happy
     about it, but I don't have time to redo the infinite element routines.
     These are needed in inf_fe_boundary.C and inf_fe.C. A proper implementation
     would subclass this class and hide all the radial function business. */
  /**
   * \returns The reference to physical map for the side/edge
   */
  std::vector<std::vector<Real>> & get_psi()
  { return psi_map; }

  /**
   * \returns The reference to physical map derivative for the side/edge
   */
  std::vector<std::vector<Real>> & get_dpsidxi()
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dpsidxi_map; }

  const std::vector<std::vector<Real>> & get_dpsidxi() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dpsidxi_map; }

  /**
   * \returns The reference to physical map derivative for the side/edge
   */
  std::vector<std::vector<Real>> & get_dpsideta()
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dpsideta_map; }

  const std::vector<std::vector<Real>> & get_dpsideta() const
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dpsideta_map; }

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

  /**
   * \returns The reference to physical map 2nd derivative for the side/edge
   */
  std::vector<std::vector<Real>> & get_d2psidxi2()
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2psidxi2_map; }

  /**
   * \returns const reference to physical map 2nd derivative for the side/edge
   */
  const std::vector<std::vector<Real>> & get_d2psidxi2() const
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2psidxi2_map; }

  /**
   * \returns The reference to physical map 2nd derivative for the side/edge
   */
  std::vector<std::vector<Real>> & get_d2psidxideta()
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2psidxideta_map; }

  /**
   * \returns const reference to physical map 2nd derivative for the side/edge
   */
  const std::vector<std::vector<Real>> & get_d2psidxideta() const
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2psidxideta_map; }

  /**
   * \returns The reference to physical map 2nd derivative for the side/edge
   */
  std::vector<std::vector<Real>> & get_d2psideta2()
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2psideta2_map; }


  /**
   * \returns const reference to physical map 2nd derivative for the side/edge
   */
  const std::vector<std::vector<Real>> & get_d2psideta2() const
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2psideta2_map; }

#endif //LIBMESH_ENABLE_SECOND_DERIVATIVES

  /**
   * \returns The reference to physical map for the element
   */
  std::vector<std::vector<Real>> & get_phi_map()
  { libmesh_assert(!calculations_started || calculate_xyz);
    calculate_xyz = true; return phi_map; }

  /**
   * \returns The reference to physical map derivative
   */
  std::vector<std::vector<Real>> & get_dphidxi_map()
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dphidxi_map; }

  /**
   * \returns The reference to physical map derivative
   */
  std::vector<std::vector<Real>> & get_dphideta_map()
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dphideta_map; }

  /**
   * \returns The reference to physical map derivative
   */
  std::vector<std::vector<Real>> & get_dphidzeta_map()
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return dphidzeta_map; }

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
  /**
   * \returns The reference to physical map 2nd derivative
   */
  std::vector<std::vector<Real>> & get_d2phidxi2_map()
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2phidxi2_map; }

  /**
   * \returns The reference to physical map 2nd derivative
   */
  std::vector<std::vector<Real>> & get_d2phidxideta_map()
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2phidxideta_map; }

  /**
   * \returns The reference to physical map 2nd derivative
   */
  std::vector<std::vector<Real>> & get_d2phidxidzeta_map()
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2phidxidzeta_map; }

  /**
   * \returns The reference to physical map 2nd derivative
   */
  std::vector<std::vector<Real>> & get_d2phideta2_map()
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2phideta2_map; }

  /**
   * \returns The reference to physical map 2nd derivative
   */
  std::vector<std::vector<Real>> & get_d2phidetadzeta_map()
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2phidetadzeta_map; }

  /**
   * \returns The reference to physical map 2nd derivative
   */
  std::vector<std::vector<Real>> & get_d2phidzeta2_map()
  { libmesh_assert(!calculations_started || calculate_d2xyz);
    calculate_d2xyz = true; return d2phidzeta2_map; }
#endif

  /* FIXME: PB: This function breaks encapsulation! Needed in FE<>::reinit and
     InfFE<>::reinit. Not sure yet if the algorithm can be redone to avoid this. */
  /**
   * \returns Writable reference to the element Jacobian times
   * the quadrature weight for each quadrature point.
   */
  std::vector<Real> & get_JxW()
  { libmesh_assert(!calculations_started || calculate_dxyz);
    calculate_dxyz = true; return JxW; }

  /**
   * Allows the user to prerequest additional calculations in between
   * two calls to reinit();
   */
  void add_calculations();

  /**
   * Set the Jacobian tolerance used for determining when the mapping fails. The mapping is
   * determined to fail if jac <= jacobian_tolerance.
   */
  void set_jacobian_tolerance(Real tol) { jacobian_tolerance = tol; }

protected:

  /**
   * Determine which values are to be calculated
   */
  void determine_calculations()
  {
    calculations_started = true;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
    // Second derivative calculations currently have first derivative
    // calculations as a prerequisite
    if (calculate_d2xyz)
      calculate_dxyz = true;
#endif
  }

  /**
   * A utility function for use by compute_*_map
   */
  void resize_quadrature_map_vectors(const unsigned int dim, unsigned int n_qp);

  /**
   * Used in \p FEMap::compute_map(), which should be
   * be usable in derived classes, and therefore protected.
   *
   * \returns The x value of the pth entry of the dxzydxi_map.
   */
  Real dxdxi_map(const unsigned int p) const   { return dxyzdxi_map[p](0); }

  /**
   * Used in \p FEMap::compute_map(), which should be
   * be usable in derived classes, and therefore protected.
   *
   * \returns The y value of the pth entry of the dxzydxi_map.
   */
  Real dydxi_map(const unsigned int p) const   { return dxyzdxi_map[p](1); }

  /**
   * Used in \p FEMap::compute_map(), which should be
   * be usable in derived classes, and therefore protected.
   *
   * \returns The z value of the pth entry of the dxzydxi_map.
   */
  Real dzdxi_map(const unsigned int p) const   { return dxyzdxi_map[p](2); }

  /**
   * Used in \p FEMap::compute_map(), which should be
   * be usable in derived classes, and therefore protected.
   *
   * \returns The x value of the pth entry of the dxzydeta_map.
   */
  Real dxdeta_map(const unsigned int p) const  { return dxyzdeta_map[p](0); }

  /**
   * Used in \p FEMap::compute_map(), which should be
   * be usable in derived classes, and therefore protected.
   *
   * \returns The y value of the pth entry of the dxzydeta_map.
   */
  Real dydeta_map(const unsigned int p) const  { return dxyzdeta_map[p](1); }

  /**
   * Used in \p FEMap::compute_map(), which should be
   * be usable in derived classes, and therefore protected.
   *
   * \returns The z value of the pth entry of the dxzydeta_map.
   */
  Real dzdeta_map(const unsigned int p) const  { return dxyzdeta_map[p](2); }

  /**
   * Used in \p FEMap::compute_map(), which should be
   * be usable in derived classes, and therefore protected.
   *
   * \returns The x value of the pth entry of the dxzydzeta_map.
   */
  Real dxdzeta_map(const unsigned int p) const { return dxyzdzeta_map[p](0); }

  /**
   * Used in \p FEMap::compute_map(), which should be
   * be usable in derived classes, and therefore protected.
   *
   * \returns The y value of the pth entry of the dxzydzeta_map.
   */
  Real dydzeta_map(const unsigned int p) const { return dxyzdzeta_map[p](1); }

  /**
   * Used in \p FEMap::compute_map(), which should be
   * be usable in derived classes, and therefore protected.
   *
   * \returns The z value of the pth entry of the dxzydzeta_map.
   */
  Real dzdzeta_map(const unsigned int p) const { return dxyzdzeta_map[p](2); }

  /**
   * The spatial locations of the quadrature points
   */
  std::vector<Point> xyz;

  /**
   * Vector of partial derivatives:
   * d(x)/d(xi), d(y)/d(xi), d(z)/d(xi)
   */
  std::vector<RealGradient> dxyzdxi_map;

  /**
   * Vector of partial derivatives:
   * d(x)/d(eta), d(y)/d(eta), d(z)/d(eta)
   */
  std::vector<RealGradient> dxyzdeta_map;

  /**
   * Vector of partial derivatives:
   * d(x)/d(zeta), d(y)/d(zeta), d(z)/d(zeta)
   */
  std::vector<RealGradient> dxyzdzeta_map;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

  /**
   * Vector of second partial derivatives in xi:
   * d^2(x)/d(xi)^2, d^2(y)/d(xi)^2, d^2(z)/d(xi)^2
   */
  std::vector<RealGradient> d2xyzdxi2_map;

  /**
   * Vector of mixed second partial derivatives in xi-eta:
   * d^2(x)/d(xi)d(eta) d^2(y)/d(xi)d(eta) d^2(z)/d(xi)d(eta)
   */
  std::vector<RealGradient> d2xyzdxideta_map;

  /**
   * Vector of second partial derivatives in eta:
   * d^2(x)/d(eta)^2
   */
  std::vector<RealGradient> d2xyzdeta2_map;

  /**
   * Vector of second partial derivatives in xi-zeta:
   * d^2(x)/d(xi)d(zeta), d^2(y)/d(xi)d(zeta), d^2(z)/d(xi)d(zeta)
   */
  std::vector<RealGradient> d2xyzdxidzeta_map;

  /**
   * Vector of mixed second partial derivatives in eta-zeta:
   * d^2(x)/d(eta)d(zeta) d^2(y)/d(eta)d(zeta) d^2(z)/d(eta)d(zeta)
   */
  std::vector<RealGradient> d2xyzdetadzeta_map;

  /**
   * Vector of second partial derivatives in zeta:
   * d^2(x)/d(zeta)^2
   */
  std::vector<RealGradient> d2xyzdzeta2_map;

#endif //LIBMESH_ENABLE_SECOND_DERIVATIVES

  /**
   * Map for partial derivatives:
   * d(xi)/d(x). Needed for the Jacobian.
   */
  std::vector<Real> dxidx_map;

  /**
   * Map for partial derivatives:
   * d(xi)/d(y). Needed for the Jacobian.
   */
  std::vector<Real> dxidy_map;

  /**
   * Map for partial derivatives:
   * d(xi)/d(z). Needed for the Jacobian.
   */
  std::vector<Real> dxidz_map;


  /**
   * Map for partial derivatives:
   * d(eta)/d(x). Needed for the Jacobian.
   */
  std::vector<Real> detadx_map;

  /**
   * Map for partial derivatives:
   * d(eta)/d(y). Needed for the Jacobian.
   */
  std::vector<Real> detady_map;

  /**
   * Map for partial derivatives:
   * d(eta)/d(z). Needed for the Jacobian.
   */
  std::vector<Real> detadz_map;


  /**
   * Map for partial derivatives:
   * d(zeta)/d(x). Needed for the Jacobian.
   */
  std::vector<Real> dzetadx_map;

  /**
   * Map for partial derivatives:
   * d(zeta)/d(y). Needed for the Jacobian.
   */
  std::vector<Real> dzetady_map;

  /**
   * Map for partial derivatives:
   * d(zeta)/d(z). Needed for the Jacobian.
   */
  std::vector<Real> dzetadz_map;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
  /**
   * Second derivatives of "xi" reference coordinate wrt physical coordinates.
   * At each qp: (xi_{xx}, xi_{xy}, xi_{xz}, xi_{yy}, xi_{yz}, xi_{zz})
   */
  std::vector<std::vector<Real>> d2xidxyz2_map;

  /**
   * Second derivatives of "eta" reference coordinate wrt physical coordinates.
   * At each qp: (eta_{xx}, eta_{xy}, eta_{xz}, eta_{yy}, eta_{yz}, eta_{zz})
   */
  std::vector<std::vector<Real>> d2etadxyz2_map;

  /**
   * Second derivatives of "zeta" reference coordinate wrt physical coordinates.
   * At each qp: (zeta_{xx}, zeta_{xy}, zeta_{xz}, zeta_{yy}, zeta_{yz}, zeta_{zz})
   */
  std::vector<std::vector<Real>> d2zetadxyz2_map;
#endif

  /**
   * Map for the shape function phi.
   */
  std::vector<std::vector<Real>> phi_map;

  /**
   * Map for the derivative, d(phi)/d(xi).
   */
  std::vector<std::vector<Real>> dphidxi_map;

  /**
   * Map for the derivative, d(phi)/d(eta).
   */
  std::vector<std::vector<Real>> dphideta_map;

  /**
   * Map for the derivative, d(phi)/d(zeta).
   */
  std::vector<std::vector<Real>> dphidzeta_map;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

  /**
   * Map for the second derivative, d^2(phi)/d(xi)^2.
   */
  std::vector<std::vector<Real>> d2phidxi2_map;

  /**
   * Map for the second derivative, d^2(phi)/d(xi)d(eta).
   */
  std::vector<std::vector<Real>> d2phidxideta_map;

  /**
   * Map for the second derivative, d^2(phi)/d(xi)d(zeta).
   */
  std::vector<std::vector<Real>> d2phidxidzeta_map;

  /**
   * Map for the second derivative, d^2(phi)/d(eta)^2.
   */
  std::vector<std::vector<Real>> d2phideta2_map;

  /**
   * Map for the second derivative, d^2(phi)/d(eta)d(zeta).
   */
  std::vector<std::vector<Real>> d2phidetadzeta_map;

  /**
   * Map for the second derivative, d^2(phi)/d(zeta)^2.
   */
  std::vector<std::vector<Real>> d2phidzeta2_map;

#endif

  /**
   * Map for the side shape functions, psi.
   */
  std::vector<std::vector<Real>> psi_map;

  /**
   * Map for the derivative of the side functions,
   * d(psi)/d(xi).
   */
  std::vector<std::vector<Real>> dpsidxi_map;

  /**
   * Map for the derivative of the side function,
   * d(psi)/d(eta).
   */
  std::vector<std::vector<Real>> dpsideta_map;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

  /**
   * Map for the second derivatives (in xi) of the
   * side shape functions.  Useful for computing
   * the curvature at the quadrature points.
   */
  std::vector<std::vector<Real>> d2psidxi2_map;

  /**
   * Map for the second (cross) derivatives in xi, eta
   * of the side shape functions.  Useful for
   * computing the curvature at the quadrature points.
   */
  std::vector<std::vector<Real>> d2psidxideta_map;

  /**
   * Map for the second derivatives (in eta) of the
   * side shape functions.  Useful for computing the
   * curvature at the quadrature points.
   */
  std::vector<std::vector<Real>> d2psideta2_map;

#endif

  /**
   * Tangent vectors on boundary at quadrature points.
   */
  std::vector<std::vector<Point>> tangents;

  /**
   * Normal vectors on boundary at quadrature points
   */
  std::vector<Point> normals;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
  /**
   * The mean curvature (= one half the sum of the principal
   * curvatures) on the boundary at the quadrature points.
   * The mean curvature is a scalar value.
   */
  std::vector<Real> curvatures;

#endif

  /**
   * Jacobian values at quadrature points
   */
  std::vector<Real> jac;

  /**
   * Jacobian*Weight values at quadrature points
   */
  std::vector<Real> JxW;

  /**
   * Have calculations with this object already been started?
   * Then all get_* functions should already have been called.
   */
  mutable bool calculations_started;

  /**
   * Should we calculate physical point locations?
   */
  mutable bool calculate_xyz;

  /**
   * Should we calculate mapping gradients?
   */
  mutable bool calculate_dxyz;

#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES

  /**
   * Should we calculate mapping hessians?
   */
  mutable bool calculate_d2xyz;

#endif

  /**
   * The Jacobian tolerance used for determining when the mapping fails. The mapping is
   * determined to fail if jac <= jacobian_tolerance. If not set by the user, this number
   * defaults to 0
   */
  Real jacobian_tolerance;

private:
  /**
   * \returns What this map has been asked to compute, for the templated
   * compute_single_point_map() and compute_face_map().
   */
  FEMapCalculations get_calculations() const;

  /**
   * A helper function used by FEMap::compute_single_point_map() to
   * compute second derivatives of the inverse map in \p data.
   */
  template <typename MapData>
  void compute_inverse_map_second_derivs(unsigned p, MapData & data) const;

  /**
   * \returns The position of a mapping node given to the templated
   * compute_single_point_map() or compute_face_map() as a Node pointer.
   */
  template <typename NodeType>
  static const Point & node_point(const NodeType * node)
  { libmesh_assert(node); return *node; }

  /**
   * \returns The position of a mapping node given to the templated
   * compute_single_point_map() or compute_face_map() as a point.
   */
  template <typename T>
  static const TypeVector<T> & node_point(const TypeVector<T> & point)
  { return point; }

  /**
   * Work vector for compute_affine_map()
   */
  std::vector<const Node *> _elem_nodes;

  /**
   * A mutex for locking the error stream for failed point inversions
   */
  static Threads::spin_mutex _point_inv_err_mutex;
};



inline FEMapCalculations
FEMap::get_calculations() const
{
  FEMapCalculations calculations;
  calculations.calculate_xyz = calculate_xyz;
  calculations.calculate_dxyz = calculate_dxyz;
#ifdef LIBMESH_ENABLE_SECOND_DERIVATIVES
  calculations.calculate_d2xyz = calculate_d2xyz;
#endif
  return calculations;
}



inline void
FEMap::init_reference_to_physical_map(unsigned int dim,
                                      const std::vector<Point> & qp,
                                      const Elem * elem)
{
  switch (dim)
  {
  case 0:
    this->init_reference_to_physical_map<0>(qp, elem);
    break;
  case 1:
    this->init_reference_to_physical_map<1>(qp, elem);
    break;
  case 2:
    this->init_reference_to_physical_map<2>(qp, elem);
    break;
  case 3:
    this->init_reference_to_physical_map<3>(qp, elem);
    break;
  default:
    libmesh_error();
  }
}

}

#endif // LIBMESH_FE_MAP_H
