// Copyright (c) 2010-2026, Lawrence Livermore National Security, LLC. Produced
// at the Lawrence Livermore National Laboratory. All Rights reserved. See files
// LICENSE and NOTICE for details. LLNL-CODE-443271.
//
// This file is part of the GLVis visualization tool and library. For more
// information and source code availability see https://glvis.org.
//
// GLVis is free software; you can redistribute it and/or modify it under the
// terms of the BSD-3 license. We welcome feedback and contributions, see file
// CONTRIBUTING.md for details.

#ifndef GLVIS_VSVECTOR_HPP
#define GLVIS_VSVECTOR_HPP

#include <mfem.hpp>
#include "gl/types.hpp"
#include "vssolution.hpp"

class VisualizationSceneVector : public VisualizationSceneSolution
{
protected:

   enum VectorElementMode
   {
      None = ElementMode::None,
      VecToScalar = ElementMode::Solution,
      InvDetJ, DetJ, Max
   };

   mfem::Vector *solx, *soly;
   int drawdisp, drawvector;

   gl3::GlDrawable vector_buf;
   gl3::GlDrawable displine_buf;
   mfem::GridFunction *VecGridF{};

   void Init();

   void NewMeshAndSolution(mfem::Mesh *new_m, mfem::Mesh *new_mc,
                           mfem::Vector *new_sol_x, mfem::Vector *new_sol_y,
                           mfem::GridFunction *new_u = nullptr);

   void GetRefinedValues(const int i, const mfem::IntegrationRule &ir,
                         mfem::Vector &vals, mfem::DenseMatrix &tr,
                         const bool do_shrink = true) override;
   int GetRefinedValuesAndNormals(int i, const mfem::IntegrationRule &ir,
                                  mfem::Vector &vals,mfem::DenseMatrix &tr,
                                  mfem::DenseMatrix &normals) override;

   double (*Vec2Scalar)(double, double);

   void DrawVector(double, double, double, double, double);

   double maxlen;
   double ArrowScale;

   mfem::Vector vc0;
   mfem::IsoparametricTransformation T0;

   int GetFunctionAutoRefineFactor() override;

   // key handlers
   static thread_local VisualizationSceneVector  *vsvector;
   int ianim, ianimmax, key_u_func;

   static void KeyDPressed();
   static void KeyNPressed();
   static void KeyBPressed();
   static void KeyvPressed();
   static void KeyVPressed();
   static void KeyuPressed();
   static void KeyUPressed();

public:
   VisualizationSceneVector(Window &win_);

   void NewMeshAndSolution(const DataState &s) override;

   void FindNewBox(bool prepare) override;
   void FindNewValueRange(bool prepare) override;

   virtual ~VisualizationSceneVector();

   std::string GetHelpString() const override;

   void PrepareDisplacedMesh();
   void PrepareLines() override
   { VisualizationSceneSolution::PrepareLines(); PrepareDisplacedMesh(); }

   int GetNumElementModes() const override { return VectorElementMode::Max; }
   bool IsElementModeAvailable(int mode) const override;
   void SetElementMode(int mode, bool print, bool update = true) override;

   virtual void PrepareVectorField();
   void ToggleVectorField();

   void ToggleDisplacements()
   {
      drawdisp = (drawdisp+1)%4;
      if (drawdisp != 1)
      {
         PrepareDisplacedMesh();
      }
   }
   void ChangeDisplacement(int idiff);

   gl3::SceneInfo GetSceneObjs() override;

   void glTF_Export() override;

   void EventUpdateColors() override { Prepare(); PrepareVectorField(); }

   // refinement factor for the vectors
   int RefineFactor;

   void CycleVec2Scalar(int print = 0);
};

#endif
