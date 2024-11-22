#ifndef MICROMORPHIC_WEAK_BOUNDARY_CONDITIONS_HPP
#define MICROMORPHIC_WEAK_BOUNDARY_CONDITIONS_HPP

#include "mfem.hpp"
#include <iostream>
#include "GlobalStaticCondensation.hpp"

void GetBoundaryVDofs(const mfem::Array<int>& BoundaryAttributes, mfem::FiniteElementSpace* fespace, 
                        mfem::Array<int>& BoundaryVDofs)
{   
    mfem::Array<int> AttributeMarker(fespace->GetMesh()->bdr_attributes.Max());
    AttributeMarker = 0;
    for (int ii=0; ii<BoundaryAttributes.Size(); ii++)
    {
        AttributeMarker[BoundaryAttributes[ii]-1] = 1;
    }
    fespace->GetEssentialTrueDofs(AttributeMarker, BoundaryVDofs);
    BoundaryVDofs.Sort();
}

void AssembleConstraintMatrix(const mfem::Array<int>& BoundaryAttributes, mfem::FiniteElementSpace* u_space,
                                mfem::FiniteElementSpace* phi_space, mfem::SparseMatrix& ConstraintMatrix)
{
    // Get the boundary dof list and nodal connectivity information
    // Note that the equation ordering is dictated by GlobalBoundaryMicroVDofs when sorted
    mfem::Array<int> GlobalBoundaryVDofs, GlobalBoundaryMicroVDofs;
    GetBoundaryVDofs(BoundaryAttributes, u_space, GlobalBoundaryVDofs);
    GetBoundaryVDofs(BoundaryAttributes, phi_space, GlobalBoundaryMicroVDofs);
    
    int dim = u_space->GetMesh()->SpaceDimension();

    // Determine the number of elements that exist on the boundary to minimize searching later
    // Loop is done in u_space as there are likely less VDofs
    mfem::Array<int> TempVDofs, ElementOnBoundaryIndices;
    ElementOnBoundaryIndices.SetSize(0);
    for (int ii=0; ii<u_space->GetNE(); ii++)
    {
        int TempDof = u_space->GetFE(ii)->GetDof();
        TempVDofs.SetSize(dim*TempDof);
        u_space->GetElementVDofs(ii, TempVDofs);

        bool OnBoundary = false;
        for (int jj=0; jj<TempVDofs.Size(); jj++)
        {
            for (int kk=0; kk<GlobalBoundaryVDofs.Size(); kk++)
            {
                if (TempVDofs[jj] == GlobalBoundaryVDofs[kk])
                {
                    ElementOnBoundaryIndices.Append(ii);
                    OnBoundary = true;
                    break;
                }
            }
            if (OnBoundary) {break;}
        }
    }

    // Initialize constraint matrix
    ConstraintMatrix = mfem::SparseMatrix(GlobalBoundaryMicroVDofs.Size(), u_space->GetVSize()+phi_space->GetVSize());
    ConstraintMatrix = 0.;

    // Initialize variables
    mfem::DenseMatrix dNdeta, dNdx;
    mfem::Array<int> VDofs, MicroVDofs, BoundaryMicroVDofIndices, MicroConnectivity;
    mfem::Vector StiffnessTerms;

    // Can probably change to loop over less indices later
    for(int qq=0; qq<ElementOnBoundaryIndices.Size(); qq++)
    {   
        // Setup micro finite element space variables
        const mfem::FiniteElement *MicroFE = phi_space->GetFE(ElementOnBoundaryIndices[qq]);
        int MicroDof = MicroFE->GetDof();
        MicroVDofs.SetSize(dim*dim*MicroDof);
        phi_space->GetElementVDofs(ElementOnBoundaryIndices[qq], MicroVDofs); // Not sorted
        BoundaryMicroVDofIndices.SetSize(0);

        // Collect indices in the micro displacment gradient space on the boundary
        for (int ii=0; ii<dim; ii++)
        {   
            for (int jj=0; jj<dim; jj++)
            {
                for (int kk=0; kk<MicroDof; kk++)
                {
                    for (int mm=0; mm<GlobalBoundaryMicroVDofs.Size(); mm++)
                    {
                        if (MicroVDofs[ii*MicroDof*dim+jj*MicroDof+kk] == GlobalBoundaryMicroVDofs[mm])
                        {
                            BoundaryMicroVDofIndices.Append(mm);
                            break;
                        }
                    }
                }
            }
        }

        // Get information from the macro finite element space and set variables accordingly
        const mfem::FiniteElement *FE = u_space->GetFE(ElementOnBoundaryIndices[qq]);
        int Dof = FE->GetDof();
        dNdeta.SetSize(Dof, dim);
        dNdx.SetSize(Dof, dim);
        VDofs.SetSize(dim*Dof); 
        u_space->GetElementVDofs(ElementOnBoundaryIndices[qq], VDofs); // Not sorted

        // Determine the connectivity for the boundary nodes in micro space
        MicroConnectivity.SetSize(BoundaryMicroVDofIndices.Size());
        MicroConnectivity = 0;
        for (int ii=0; ii<MicroConnectivity.Size(); ii++)
        {
            int TargetDof = GlobalBoundaryMicroVDofs[BoundaryMicroVDofIndices[ii]];
            for (int jj=0; jj<ElementOnBoundaryIndices.Size(); jj++)
            {
                int TempDof = phi_space->GetFE(ElementOnBoundaryIndices[jj])->GetDof();
                TempVDofs.SetSize(dim*dim*TempDof);
                phi_space->GetElementVDofs(ElementOnBoundaryIndices[jj], TempVDofs);

                for (int kk=0; kk<TempVDofs.Size(); kk++)
                {
                    if (TargetDof == TempVDofs[kk])
                    {
                        MicroConnectivity[ii] += 1;
                    }
                } 
            }
        }

        // Set integration rule and get transformation for the element
        const mfem::IntegrationRule *int_rule = &mfem::IntRules.Get(FE->GetGeomType(), 2*FE->GetOrder());
        auto Tr = u_space->GetElementTransformation(ElementOnBoundaryIndices[qq]);

        // Compute the stiffness terms (macro finite element space!)
        StiffnessTerms.SetSize(dim*Dof);
        StiffnessTerms = 0.;
        for(int ip=0; ip<int_rule->GetNPoints(); ip++)
        {
            const mfem::IntegrationPoint &int_point = int_rule->IntPoint(ip);
            Tr->SetIntPoint(&int_point);
            FE->CalcDShape(int_point, dNdeta);
            mfem::Mult(dNdeta, Tr->InverseJacobian(), dNdx);

            // StiffnessTerms are ordered (all) dN/dx, dN/dy, dN/dz
            for(int ii=0; ii<dim; ii++)
            {
                for (int jj=0; jj<Dof; jj++)
                {
                    StiffnessTerms[ii*Dof+jj] += int_point.weight * dNdx(jj, ii);
                }
            }
        }

        int nn = BoundaryMicroVDofIndices.Size()/(dim*dim);
        int EqNo, ConFac;

        for (int ii=0; ii<dim; ii++)
        {
            for (int jj=0; jj<dim; jj++)
            {
                for(int kk=0; kk<nn; kk++)
                {
                    EqNo = BoundaryMicroVDofIndices[ii*nn*dim+jj*nn+kk];
                    ConFac = MicroConnectivity[ii*nn*dim+jj*nn+kk];
                    for (int mm=0; mm<Dof; mm++)
                    {
                        if (ii == jj)
                        {
                            ConstraintMatrix.Add(EqNo, VDofs[ii*Dof+mm], StiffnessTerms[jj*Dof+mm]/ConFac);
                        }
                        else
                        {
                            ConstraintMatrix.Add(EqNo, VDofs[ii*Dof+mm], StiffnessTerms[jj*Dof+mm]/(2.*ConFac));
                            ConstraintMatrix.Add(EqNo, VDofs[jj*Dof+mm], StiffnessTerms[ii*Dof+mm]/(2.*ConFac));
                        }
                    }
                    ConstraintMatrix.Set(EqNo, u_space->GetVSize()+GlobalBoundaryMicroVDofs[EqNo], -1.);
                }
            }
        }
    }
    ConstraintMatrix.Finalize();
}   

void EstimateConstraintError(GlobalStaticCondensation &cond_sys)
{
    mfem::Vector SolvedRHS(cond_sys.ConstraintMatrix().Height());
    cond_sys.ConstraintMatrix().Mult(cond_sys.SolutionVector(), SolvedRHS);
    double Error = 0.;
    for (int xx=0; xx<SolvedRHS.Size(); xx++)
    {
        Error += std::abs(cond_sys.RHSConstraintVector()[xx] - SolvedRHS[xx]);
    }
    std::cout << "Constraint Equation Error: " << Error << "\n";
}

#endif
