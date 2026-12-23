// libmesh includes
#include "libmesh/elem.h"
#include "libmesh/fe.h"
#include "libmesh/mesh.h"
#include "libmesh/mesh_generation.h"
#include "libmesh/mesh_modification.h"
#include "libmesh/node.h"
#include "libmesh/quadrature_gauss.h"

// unit test includes
#include "test_comm.h"

#include "libmesh_cppunit.h"

// C++ includes
#include <algorithm>
#include <cmath>
#include <limits>

using namespace libMesh;

/**
 * Verifies the element cache that lets FE::reinit() skip recomputing the
 * shape functions of families whose shape functions depend on the element
 * shape: it must not be used for an element whose nodes moved, and it
 * must be used for a translated copy of the cached element.
 */
class FECacheTest : public CppUnit::TestCase
{
public:
  LIBMESH_CPPUNIT_TEST_SUITE(FECacheTest);

#if LIBMESH_DIM > 1
  CPPUNIT_TEST(testNedelecOneMovedNode);
  CPPUNIT_TEST(testRaviartThomasMovedNode);
  CPPUNIT_TEST(testNedelecOneMovedNodeFar);
  CPPUNIT_TEST(testNedelecOneTranslated);
  CPPUNIT_TEST(testRaviartThomasTranslated);
#endif

  CPPUNIT_TEST_SUITE_END();

public:
  void setUp() {}
  void tearDown() {}

#if LIBMESH_DIM > 1
  void testNedelecOneMovedNode() { testMovedNode(NEDELEC_ONE); }
  void testRaviartThomasMovedNode() { testMovedNode(RAVIART_THOMAS); }
  void testNedelecOneMovedNodeFar() { testMovedNode(NEDELEC_ONE, /*far=*/true); }
  void testNedelecOneTranslated() { testTranslated(NEDELEC_ONE); }
  void testRaviartThomasTranslated() { testTranslated(RAVIART_THOMAS); }
#endif

private:
  typedef std::vector<std::vector<RealGradient>> ShapeValues;

  // The shape function values of a newly built FE on \p elem
  static ShapeValues freshPhi(const FEType & fe_type, const Elem * elem);

  // The largest difference between corresponding shape function values
  static Real maxDiff(const ShapeValues & a, const ShapeValues & b);

  // Reinitializes an FE on an element, moves a node of that element by
  // a typical finite difference perturbation and reinitializes the FE
  // again; the shape function values must be those of the moved element.
  // With far the element is far from the origin in x, where the
  // round-off of its x coordinates is much larger than the perturbation.
  void testMovedNode(const FEFamily family, const bool far = false);

  // Reinitializes an FE on an element and on a translated copy of it,
  // whose node positions relative to each other differ from the
  // original ones only by round-off; the shape function values of the
  // original element must be reused.
  void testTranslated(const FEFamily family);
};

FECacheTest::ShapeValues FECacheTest::freshPhi(const FEType & fe_type, const Elem * elem)
{
  std::unique_ptr<FEVectorBase> fe(FEVectorBase::build(elem->dim(), fe_type));
  const ShapeValues & phi = fe->get_phi();
  QGauss qrule(elem->dim(), fe_type.default_quadrature_order());
  fe->attach_quadrature_rule(&qrule);
  fe->reinit(elem);
  return phi;
}

Real FECacheTest::maxDiff(const ShapeValues & a, const ShapeValues & b)
{
  CPPUNIT_ASSERT_EQUAL(a.size(), b.size());

  Real diff = 0;
  for (auto i : index_range(a))
    {
      CPPUNIT_ASSERT_EQUAL(a[i].size(), b[i].size());
      for (auto qp : index_range(a[i]))
        diff = std::max(diff, (a[i][qp] - b[i][qp]).norm());
    }
  return diff;
}

void FECacheTest::testMovedNode(const FEFamily family, const bool far)
{
  LOG_UNIT_TEST;

  // The usual finite difference perturbation of a quantity of order
  // one, here the node coordinates of the unit square
  const Real delta = std::sqrt(std::numeric_limits<Real>::epsilon());

  // An offset whose round-off, epsilon * offset = delta^(3/4), is far
  // above the perturbation while the unit element is still well
  // resolved
  const Real offset = far ? std::pow(delta, Real(-1.25)) : 0;

  // NEDELEC_ONE and RAVIART_THOMAS need the edge nodes of QUAD8
  Mesh mesh(*TestCommWorld);
  MeshTools::Generation::build_square(mesh, 1, 1, offset, offset + 1, 0., 1., QUAD8);

  auto elem_range = mesh.active_local_element_ptr_range();
  if (elem_range.begin() == elem_range.end())
    return;
  const Elem * elem = *(elem_range.begin());

  const FEType fe_type(FIRST, family);
  std::unique_ptr<FEVectorBase> fe(FEVectorBase::build(2, fe_type));
  const ShapeValues & phi = fe->get_phi();
  QGauss qrule(2, fe_type.default_quadrature_order());
  fe->attach_quadrature_rule(&qrule);

  fe->reinit(elem);
  const ShapeValues phi_unmoved = phi;

  // Moving the vertex with the largest coordinates outward keeps the
  // edge orientations, which a change of would by itself make the FE
  // recompute the shape functions. Far from the origin the move in x
  // is below the resolution of the coordinate and only y changes.
  Node & node = mesh.node_ref(elem->node_id(2));
  node(0) += delta;
  node(1) += delta;

  fe->reinit(elem);

  const ShapeValues phi_moved = freshPhi(fe_type, elem);

  // Both FEs evaluate the same shape functions on the same element,
  // while values left over from the unmoved element are off by a
  // multiple of delta
  const Real tol = TOLERANCE * delta;
  LIBMESH_ASSERT_FP_EQUAL(0, maxDiff(phi, phi_moved), tol);
  CPPUNIT_ASSERT(maxDiff(phi_unmoved, phi_moved) > tol);
}

void FECacheTest::testTranslated(const FEFamily family)
{
  LOG_UNIT_TEST;

  // Nothing is reused when the cache is switched off
  if (libMesh::on_command_line("--disable-caching"))
    return;

  Mesh mesh(*TestCommWorld);
  MeshTools::Generation::build_square(mesh, 1, 1, 0., 0.3, 0., 0.7, QUAD8);

  auto elem_range = mesh.active_local_element_ptr_range();
  if (elem_range.begin() == elem_range.end())
    return;
  const Elem * elem = *(elem_range.begin());

  const FEType fe_type(FIRST, family);
  std::unique_ptr<FEVectorBase> fe(FEVectorBase::build(2, fe_type));
  const ShapeValues & phi = fe->get_phi();
  QGauss qrule(2, fe_type.default_quadrature_order());
  fe->attach_quadrature_rule(&qrule);

  fe->reinit(elem);
  const ShapeValues phi_original = phi;

  // A translation that is large compared to the element and not a
  // floating point number, so that rounding the translated coordinates
  // changes the node positions relative to each other by much more
  // than the machine precision times the element size
  const Real shift = Real(1e5) / 3;
  MeshTools::Modification::translate(mesh, shift, -shift);

  fe->reinit(elem);

  // Reused values are exactly the original ones, whereas values
  // recomputed on the translated element differ from them by round-off
  CPPUNIT_ASSERT(maxDiff(phi_original, freshPhi(fe_type, elem)) > 0);
  CPPUNIT_ASSERT(maxDiff(phi, phi_original) == 0);
}

CPPUNIT_TEST_SUITE_REGISTRATION(FECacheTest);
