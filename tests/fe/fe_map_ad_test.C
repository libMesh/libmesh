#include <libmesh/libmesh_config.h>

#ifdef LIBMESH_HAVE_METAPHYSICL

#include <libmesh/dense_matrix_base_impl.h>
#include <libmesh/dense_matrix_impl.h>
#include <libmesh/elem.h>
#include <libmesh/fe_base.h>
#include <libmesh/fe_map_impl.h>
#include <libmesh/node.h>
#include <libmesh/quadrature_gauss.h>
#include <libmesh/tensor_value.h>

#include "metaphysicl/dualnumberarray.h"

#include <cmath>
#include <limits>
#include <memory>
#include <vector>

#include "libmesh_cppunit.h"


using namespace libMesh;

namespace
{
// One derivative for each coordinate of each node of a HEX27
constexpr unsigned int n_derivs = 27 * LIBMESH_DIM;

typedef MetaPhysicL::DualNumber<Real, MetaPhysicL::NumberArray<n_derivs, Real>> ADType;
}

namespace libMesh
{
// DenseMatrix<ADType>, which FEMap uses for the inverse map second
// derivatives of 2D elements in 3D space, has no BLAS support.  Its
// use_blas_lapack is false, so these are never called.
template <>
void
DenseMatrix<ADType>::_multiply_blas(const DenseMatrixBase<ADType> &, _BLAS_Multiply_Flag)
{
  libmesh_error();
}

template <>
void
DenseMatrix<ADType>::_matvec_blas(ADType, ADType, DenseVector<ADType> &,
                                  const DenseVector<ADType> &, bool) const
{
  libmesh_error();
}
}


class FEMapADTest : public CppUnit::TestCase
{
public:
  LIBMESH_CPPUNIT_TEST_SUITE( FEMapADTest );

#if LIBMESH_DIM > 1
  CPPUNIT_TEST( testQuad9 );
#endif
#if LIBMESH_DIM > 2
  CPPUNIT_TEST( testEdge3 );
  CPPUNIT_TEST( testQuad9Tilted );
  CPPUNIT_TEST( testHex27 );
#endif

  CPPUNIT_TEST_SUITE_END();

private:

  // The central difference step for the node coordinates, which are of
  // order one: the cube root of the machine epsilon balances the
  // truncation error, of order step^2, and the round-off error, of
  // order epsilon/step
  static Real fd_step() { return std::cbrt(std::numeric_limits<Real>::epsilon()); }

  // The tolerance for the central differences: both of their errors
  // are of order fd_step^2, and the inverse of the Jacobian of these
  // mildly distorted elements amplifies them by a factor of order one,
  // so the factor 100 leaves a margin of more than an order of magnitude
  static Real fd_tol() { return 100 * fd_step() * fd_step(); }

  // The tolerance for comparing the values to those of the Real map,
  // which differ only by round-off
  static constexpr Real value_tol = TOLERANCE * TOLERANCE;

  // The map quantities that are compared, at all quadrature points
  struct MapValues
  {
    std::vector<Real> JxW;
    std::vector<Point> xyz;
    std::vector<Point> normals;
    std::vector<std::vector<Real>> inverse_map;
  };

#if LIBMESH_DIM > 2
  // Rotations by 0.7 about the z axis and then by 0.9 about the x axis,
  // arbitrary angles that take the x axis and the xy plane well away
  // from all coordinate axes and planes
  static RealTensorValue tilt_rotation();
#endif

  // A curved element of type elem_type with nodes in nodes, perturbed
  // smoothly from the reference element so the map has no symmetry.
  // With tilt the element is rotated by tilt_rotation().  With reverse
  // the first reference coordinate is mirrored, which on an edge
  // reverses the order of the end nodes.
  std::unique_ptr<Elem> build_elem(const ElemType elem_type,
                                   std::vector<std::unique_ptr<Node>> & nodes,
                                   const bool tilt,
                                   const bool reverse);

  // The inverse map entries of data at quadrature point qp
  template <typename MapData>
  static auto inverse_map(const MapData & data, const unsigned int dim,
                          const unsigned int qp);

  // The Real map of elem, or of its side s unless s is invalid_uint, as
  // computed by fe
  static MapValues real_map(FEBase & fe, const Elem & elem, const unsigned int s);

  // Resizes the vectors of map that compute_single_point_map() fills
  static void resize(FEMapData<ADType> & map, const unsigned int n_qp);

  // Checks that the derivative of ad with respect to the node
  // coordinate derivative_index matches the central difference of the
  // Real values plus and minus
  static void check_derivative(const ADType & ad, const Real plus,
                               const Real minus,
                               const unsigned int derivative_index);

  // Compares the AD map of an element of type elem_type and of its
  // sides, built by build_elem(), to the Real map and its central
  // differences
  void testElem(const ElemType elem_type,
                const bool tilt = false,
                const bool reverse = false);

public:
  // An edge off the coordinate axes, with both orders of its end nodes
  void testEdge3();

  void testQuad9() { LOG_UNIT_TEST; testElem(QUAD9); }

  // A curved quadrilateral well outside the xy plane
  void testQuad9Tilted() { LOG_UNIT_TEST; testElem(QUAD9, /*tilt=*/true); }

  void testHex27() { LOG_UNIT_TEST; testElem(HEX27); }
};


#if LIBMESH_DIM > 2
RealTensorValue FEMapADTest::tilt_rotation()
{
  const Real cz = std::cos(0.7), sz = std::sin(0.7);
  const Real cx = std::cos(0.9), sx = std::sin(0.9);
  const RealTensorValue rz(cz, -sz, 0, sz, cz, 0, 0, 0, 1);
  const RealTensorValue rx(1, 0, 0, 0, cx, -sx, 0, sx, cx);
  return rx * rz;
}
#endif


std::unique_ptr<Elem> FEMapADTest::build_elem(const ElemType elem_type,
                                              std::vector<std::unique_ptr<Node>> & nodes,
                                              const bool tilt,
                                              const bool reverse)
{
  std::unique_ptr<Elem> elem = Elem::build(elem_type);
  nodes.clear();
  for (const auto n : elem->node_index_range())
    {
      Point r = elem->master_point(n);
      if (reverse)
        r(0) = -r(0);
      Point x(r(0) + 0.1*r(1)*r(1) + 0.05*std::sin(Real(n)),
              r(1) + 0.05*std::cos(Real(2*n)));
#if LIBMESH_DIM > 2
      x(1) += 0.1*r(0)*r(2);
      x(2) = 0.1*r(0)*r(1) + 0.05*std::sin(Real(3*n));
      if (elem->dim() > 2)
        x(2) += r(2);
      if (tilt)
        x = tilt_rotation() * x;
#else
      libmesh_ignore(tilt);
#endif
      nodes.push_back(Node::build(x, n));
      elem->set_node(n, nodes.back().get());
    }
  return elem;
}


template <typename MapData>
auto FEMapADTest::inverse_map(const MapData & data, const unsigned int dim,
                              const unsigned int qp)
{
  std::vector<typename std::decay<decltype(data.dxidx_map[qp])>::type>
    entries {data.dxidx_map[qp], data.dxidy_map[qp], data.dxidz_map[qp]};
  if (dim > 1)
    entries.insert(entries.end(),
                   {data.detadx_map[qp], data.detady_map[qp], data.detadz_map[qp]});
  if (dim > 2)
    entries.insert(entries.end(),
                   {data.dzetadx_map[qp], data.dzetady_map[qp], data.dzetadz_map[qp]});
  return entries;
}


FEMapADTest::MapValues FEMapADTest::real_map(FEBase & fe, const Elem & elem,
                                             const unsigned int s)
{
  if (s == libMesh::invalid_uint)
    fe.reinit(&elem);
  else
    fe.reinit(&elem, s);

  MapValues values;
  values.JxW = fe.get_JxW();
  values.xyz = fe.get_xyz();
  if (s != libMesh::invalid_uint)
    values.normals = fe.get_normals();
  else
    for (const auto qp : index_range(values.JxW))
      {
        std::vector<Real> entries {fe.get_dxidx()[qp], fe.get_dxidy()[qp], fe.get_dxidz()[qp]};
        if (elem.dim() > 1)
          entries.insert(entries.end(),
                         {fe.get_detadx()[qp], fe.get_detady()[qp], fe.get_detadz()[qp]});
        if (elem.dim() > 2)
          entries.insert(entries.end(),
                         {fe.get_dzetadx()[qp], fe.get_dzetady()[qp], fe.get_dzetadz()[qp]});
        values.inverse_map.push_back(entries);
      }
  return values;
}


void FEMapADTest::resize(FEMapData<ADType> & map, const unsigned int n_qp)
{
  map.xyz.resize(n_qp);
  map.dxyzdxi_map.resize(n_qp);
  map.dxyzdeta_map.resize(n_qp);
  map.dxyzdzeta_map.resize(n_qp);
  for (auto * v : {&map.dxidx_map, &map.dxidy_map, &map.dxidz_map,
                   &map.detadx_map, &map.detady_map, &map.detadz_map,
                   &map.dzetadx_map, &map.dzetady_map, &map.dzetadz_map,
                   &map.jac, &map.JxW})
    v->resize(n_qp);
}


void FEMapADTest::check_derivative(const ADType & ad, const Real plus,
                                   const Real minus,
                                   const unsigned int derivative_index)
{
  const Real fd = (plus - minus) / (2 * fd_step());
  LIBMESH_ASSERT_FP_EQUAL(fd, ad.derivatives()[derivative_index],
                          fd_tol() * std::max(Real(1), std::abs(fd)));
}


void FEMapADTest::testElem(const ElemType elem_type,
                           const bool tilt,
                           const bool reverse)
{
  std::vector<std::unique_ptr<Node>> nodes;
  const std::unique_ptr<Elem> elem = build_elem(elem_type, nodes, tilt, reverse);
  const unsigned int dim = elem->dim();
  const FEType fe_type(elem->default_order(), LAGRANGE);

  // The node positions, with derivatives with respect to their
  // coordinates
  std::vector<VectorValue<ADType>> ad_nodes(elem->n_nodes());
  for (const auto n : elem->node_index_range())
    for (const auto d : make_range(LIBMESH_DIM))
      {
        ad_nodes[n](d) = elem->point(n)(d);
        ad_nodes[n](d).derivatives()[n*LIBMESH_DIM + d] = 1;
      }

  // The map of the side s for s < n_sides, else of the element
  for (const auto s : make_range(elem->n_sides() + 1))
    {
      const bool on_side = (s < elem->n_sides());
      const unsigned int side = on_side ? s : libMesh::invalid_uint;

      QGauss qrule(on_side ? dim - 1 : dim, FOURTH);
      std::unique_ptr<FEBase> fe = FEBase::build(dim, fe_type);
      fe->attach_quadrature_rule(&qrule);
      fe->get_JxW();
      fe->get_xyz();
      if (on_side)
        fe->get_normals();
      else
        fe->get_dxidx();

      const MapValues values = real_map(*fe, *elem, side);
      const FEMap & fe_map = fe->get_fe_map();
      const unsigned int n_qp = qrule.n_points();

      // The element map at the quadrature points, which on a side
      // supplies the derivatives of the parent's map
      FEMapData<ADType> elem_map;
      FEMapCalculations elem_calculations;
      elem_calculations.calculate_xyz = !on_side;
      elem_calculations.calculate_dxyz = true;
      resize(elem_map, n_qp);
      const std::vector<Real> unit_weights(n_qp, 1.);
      for (const auto qp : make_range(n_qp))
        fe_map.compute_single_point_map(dim, on_side ? unit_weights : qrule.get_weights(),
                                        elem.get(), qp, ad_nodes,
                                        /*compute_second_derivatives=*/false,
                                        elem_calculations, elem_map);

      FEMapData<ADType> side_map;
      if (on_side)
        {
          const std::unique_ptr<const Elem> side_elem = elem->build_side_ptr(s);
          std::vector<VectorValue<ADType>> ad_side_nodes;
          for (const auto i : side_elem->node_index_range())
            ad_side_nodes.push_back(ad_nodes[elem->local_side_node(s, i)]);

          // The parent's map derivatives at the side points come from
          // the element map
          FEMapCalculations side_calculations;
          side_calculations.calculate_xyz = true;
          side_calculations.calculate_dxyz = true;
          fe_map.compute_face_map(dim, qrule.get_weights(), side_elem.get(),
                                  ad_side_nodes, elem_map.dxyzdxi_map,
                                  elem_map.dxyzdeta_map, side_calculations, side_map);
        }

      const FEMapData<ADType> & ad_map = on_side ? side_map : elem_map;

      // The values match those of the Real map
      for (const auto qp : make_range(n_qp))
        {
          LIBMESH_ASSERT_FP_EQUAL(values.JxW[qp], ad_map.JxW[qp].value(), value_tol);
          for (const auto d : make_range(LIBMESH_DIM))
            {
              LIBMESH_ASSERT_FP_EQUAL(values.xyz[qp](d), ad_map.xyz[qp](d).value(), value_tol);
              if (on_side)
                LIBMESH_ASSERT_FP_EQUAL(values.normals[qp](d), ad_map.normals[qp](d).value(),
                                        value_tol);
            }
          if (!on_side)
            {
              const auto ad_inverse_map = inverse_map(ad_map, dim, qp);
              for (const auto i : index_range(ad_inverse_map))
                LIBMESH_ASSERT_FP_EQUAL(values.inverse_map[qp][i], ad_inverse_map[i].value(),
                                        value_tol);
            }
        }

      // The derivatives match central differences of the Real map
      for (const auto n : elem->node_index_range())
        for (const auto d : make_range(LIBMESH_DIM))
          {
            const unsigned int derivative_index = n*LIBMESH_DIM + d;
            Node & node = *nodes[n];
            const Real x = node(d);
            node(d) = x + fd_step();
            const MapValues plus = real_map(*fe, *elem, side);
            node(d) = x - fd_step();
            const MapValues minus = real_map(*fe, *elem, side);
            node(d) = x;

            for (const auto qp : make_range(n_qp))
              {
                check_derivative(ad_map.JxW[qp], plus.JxW[qp], minus.JxW[qp],
                                 derivative_index);
                if (on_side)
                  for (const auto c : make_range(LIBMESH_DIM))
                    check_derivative(ad_map.normals[qp](c), plus.normals[qp](c),
                                     minus.normals[qp](c), derivative_index);
                else
                  {
                    const auto ad_inverse_map = inverse_map(ad_map, dim, qp);
                    for (const auto i : index_range(ad_inverse_map))
                      check_derivative(ad_inverse_map[i], plus.inverse_map[qp][i],
                                       minus.inverse_map[qp][i], derivative_index);
                  }
              }
          }
    }
}


void FEMapADTest::testEdge3()
{
  LOG_UNIT_TEST;
  testElem(EDGE3, /*tilt=*/true);
  testElem(EDGE3, /*tilt=*/true, /*reverse=*/true);
}


CPPUNIT_TEST_SUITE_REGISTRATION( FEMapADTest );

#endif // LIBMESH_HAVE_METAPHYSICL
