// Copyright (c) 2026 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.
//
// Alternatively, this file may be used under the terms of Open CASCADE
// commercial license or contractual agreement.

#include <GeomLProp_SLProps.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Precision.hxx>
#include <gp_Ax3.hxx>

#include <gtest/gtest.h>

#include <cmath>

namespace
{
constexpr double THE_RADIUS = 2.0;
constexpr double THE_MAJOR  = 5.0;
constexpr double THE_MINOR  = 1.0;

GeomLProp_SLProps makeSphereProps()
{
  return GeomLProp_SLProps(new Geom_SphericalSurface(gp_Ax3(), THE_RADIUS),
                           0.3,
                           0.2,
                           2,
                           Precision::Confusion());
}
} // namespace

// Each accessor is the first call on a new object, so nothing is computed before it.
TEST(GeomLProp_SLPropsTest, Curvature_FirstCallAfterConstruction_IsComputed)
{
  const double aCurvature = 1.0 / THE_RADIUS;
  EXPECT_NEAR(std::abs(makeSphereProps().MaxCurvature()), aCurvature, Precision::Angular());
  EXPECT_NEAR(std::abs(makeSphereProps().MinCurvature()), aCurvature, Precision::Angular());
  EXPECT_NEAR(std::abs(makeSphereProps().MeanCurvature()), aCurvature, Precision::Angular());
  EXPECT_NEAR(makeSphereProps().GaussianCurvature(), aCurvature * aCurvature, Precision::Angular());
}

// The Gaussian curvature of a torus is cos(V) / (r * (R + r * cos(V))).
TEST(GeomLProp_SLPropsTest, Curvature_FirstCallAfterSetParameters_IsOfNewPoint)
{
  const occ::handle<Geom_ToroidalSurface> aTorus =
    new Geom_ToroidalSurface(gp_Ax3(), THE_MAJOR, THE_MINOR);
  GeomLProp_SLProps aProps(aTorus, 2, Precision::Confusion());
  for (const double aV : {0.0, 0.5 * M_PI, M_PI, 2.0})
  {
    aProps.SetParameters(0.7, aV);
    const double anExpected = std::cos(aV) / (THE_MINOR * (THE_MAJOR + THE_MINOR * std::cos(aV)));
    EXPECT_NEAR(aProps.GaussianCurvature(), anExpected, Precision::Angular()) << "V = " << aV;
  }
}

// On a new object the two stored curvatures are equal, so a torus must not be reported as umbilic.
TEST(GeomLProp_SLPropsTest, IsUmbilic_FirstCallAfterConstruction_IsComputed)
{
  const occ::handle<Geom_ToroidalSurface> aTorus =
    new Geom_ToroidalSurface(gp_Ax3(), THE_MAJOR, THE_MINOR);
  GeomLProp_SLProps aProps(aTorus, 0.0, 0.0, 2, Precision::Confusion());
  const bool        isUmbilic = aProps.IsUmbilic();
  EXPECT_FALSE(isUmbilic);
  EXPECT_EQ(isUmbilic, aProps.IsUmbilic());
}
