#ifndef MICROMORPHIC_PARTIAL_ASSEMBLY_KERNELS_HPP
#define MICROMORPHIC_PARTIAL_ASSEMBLY_KERNELS_HPP

#include "mfem.hpp"
#include "mfem/general/forall.hpp"
#include "mfem/linalg/tensor.hpp"

// NOTE: all arrays that will be copied to GPU are marked with _dev

template<int dim>
void MicromorphicTopLeftAddMultPA(const int nDofs, const mfem::FiniteElementSpace& trial_fespace,
                                    const mfem::CoefficientVector& Lambda, const mfem::CoefficientVector& Mu,
                                    const mfem::CoefficientVector& b1, const mfem::CoefficientVector& b2,
                                    const mfem::CoefficientVector& b3, const mfem::CoefficientVector& g1,
                                    const mfem::CoefficientVector& g2, const mfem::GeometricFactors& geom, 
                                    const mfem::DofToQuad& maps, mfem::QuadratureFunction& q_vec_D, 
                                    const mfem::Vector& x, mfem::Vector& y)
{
    static constexpr int d = dim;
    const auto &ir = q_vec_D.GetIntRule(0); // Assumes all elements are the same
    const int numPoints = ir.GetNPoints();
    const int numEls = trial_fespace.GetNE();

    const mfem::QuadratureInterpolator *QuadInterp = trial_fespace.GetQuadratureInterpolator(ir);
    QuadInterp->SetOutputLayout(mfem::QVectorLayout::byNODES); // Must have byNODES ordering to work
    QuadInterp->PhysDerivatives(x, q_vec_D);

    const auto Lambda_dev = mfem::Reshape(Lambda.Read(), numPoints, numEls);
    const auto Mu_dev = mfem::Reshape(Mu.Read(), numPoints, numEls);
    const auto b1_dev = mfem::Reshape(b1.Read(), numPoints, numEls);
    const auto b2_dev = mfem::Reshape(b2.Read(), numPoints, numEls);
    const auto b3_dev = mfem::Reshape(b3.Read(), numPoints, numEls);
    const auto g1_dev = mfem::Reshape(g1.Read(), numPoints, numEls);
    const auto g2_dev = mfem::Reshape(g2.Read(), numPoints, numEls);

    const auto J_dev = mfem::Reshape(geom.J.Read(), numPoints, d, d, numEls);
    auto Q_D_dev = mfem::Reshape(q_vec_D.ReadWrite(), numPoints, d, d, numEls);
    const mfem::real_t* ipWeights_dev = ir.GetWeights().Read();

    mfem::forall_2D(numEls, numPoints, 1, [=] MFEM_HOST_DEVICE (int e)
    {
        MFEM_FOREACH_THREAD(p, x, numPoints)
        {
            auto invJ = mfem::internal::inv(mfem::internal::make_tensor<d, d>([&](int i, int j) {return J_dev(p,i,j,e);}));
            const mfem::real_t weight = ipWeights_dev[p] / mfem::internal::det(invJ); // Note 1/det(invJ) = det(J))

            mfem::internal::tensor<mfem::real_t, d, d> grad_u;
            for (int i=0; i<d; i++)
            {
                for (int j=0; j<d; j++)
                {
                    grad_u(i,j) = Q_D_dev(p,i,j,e);
                }
            }

            mfem::real_t div = 0.;
            for (int i=0; i<d; i++)
            {
                div += grad_u(i,i);
            }

            for (int v=0; v<d; v++)
            {
                for (int i=0; i<d; i++)
                {
                    mfem::real_t term1 = 0.;
                    mfem::real_t term2 = 0.;
                    mfem::real_t term3 = (Lambda_dev(p,e)+b1_dev(p,e)+2.*g1_dev(p,e))*invJ(v,i)*div;
                    for (int j=0; j<d; j++)
                    {
                        term1 += (Mu_dev(p,e)+b2_dev(p,e)+2.*g2_dev(p,e))*invJ(v,j)*grad_u(i,j); 
                        term2 += (Mu_dev(p,e)+b3_dev(p,e)+2.*g2_dev(p,e))*invJ(v,j)*grad_u(j,i);
                    }
                    Q_D_dev(p,v,i,e) = weight*(term1+term2+term3);
                }
            }
        }
    });

    const auto Q_D_dev_mod = mfem::Reshape(q_vec_D.Read(), numPoints, d, d, numEls);
    const auto G_dev = mfem::Reshape(maps.G.Read(), numPoints, d, nDofs);
    auto y_dev = mfem::Reshape(y.ReadWrite(), nDofs, d, numEls);

    mfem::forall_2D(numEls, d, nDofs, [=] MFEM_HOST_DEVICE (int e)
    {
        MFEM_FOREACH_THREAD(i, y, nDofs)
        {
            MFEM_FOREACH_THREAD(q, x, d)
            {
                mfem::real_t sum = 0.;
                for (int p=0; p<numPoints; p++)
                {
                    for (int m=0; m<d; m++)
                    {
                        sum += Q_D_dev_mod(p,m,q,e)*G_dev(p,m,i);
                    }
                }
                y_dev(i,q,e) += sum;
            }
        }
    });
}

template<int dim>
void MicromorphicTopRightAddMultPA(const int nDofs, const mfem::FiniteElementSpace& trial_fespace,
                                    const mfem::CoefficientVector& b1, const mfem::CoefficientVector& b2,
                                    const mfem::CoefficientVector& b3, const mfem::CoefficientVector& g1,
                                    const mfem::CoefficientVector& g2, const mfem::GeometricFactors& geom, 
                                    const mfem::DofToQuad& maps, mfem::QuadratureFunction& q_vec_N, 
                                    const mfem::Vector& x, mfem::Vector& y)
{
    static constexpr int d = dim;
    const auto &ir = q_vec_N.GetIntRule(0); // Assumes all elements are the same
    const int numPoints = ir.GetNPoints();
    const int numEls = trial_fespace.GetNE(); 

    const mfem::QuadratureInterpolator *QuadInterp = trial_fespace.GetQuadratureInterpolator(ir);
    QuadInterp->SetOutputLayout(mfem::QVectorLayout::byNODES); // Must have byNODES ordering to work
    QuadInterp->Values(x, q_vec_N); 

    const auto b1_dev = mfem::Reshape(b1.Read(), numPoints, numEls);
    const auto b2_dev = mfem::Reshape(b2.Read(), numPoints, numEls);
    const auto b3_dev = mfem::Reshape(b3.Read(), numPoints, numEls);
    const auto g1_dev = mfem::Reshape(g1.Read(), numPoints, numEls);
    const auto g2_dev = mfem::Reshape(g2.Read(), numPoints, numEls);
    
    const auto J_dev = mfem::Reshape(geom.J.Read(), numPoints, d, d, numEls);
    auto Q_N_dev = mfem::Reshape(q_vec_N.ReadWrite(), numPoints, d*d, numEls); // Use flat representation of phi
    const mfem::real_t* ipWeights_dev = ir.GetWeights().Read();

    mfem::forall_2D(numEls, numPoints, 1, [=] MFEM_HOST_DEVICE (int e)
    {
        MFEM_FOREACH_THREAD(p, x, numPoints)
        {
            auto invJ = mfem::internal::inv(mfem::internal::make_tensor<d, d>([&](int i, int j) {return J_dev(p,i,j,e);}));
            const mfem::real_t weight = ipWeights_dev[p] / mfem::internal::det(invJ); // Note 1/det(invJ) = det(J))

            mfem::internal::tensor<mfem::real_t, d, d> phi;
            for (int i=0; i<d; i++)
            {
                for (int j=0; j<d; j++)
                {
                    phi(i,j) = Q_N_dev(p,i*d+j,e);
                }
            }

            mfem::real_t div = 0.;
            for (int i=0; i<d; i++)
            {
                div += phi(i,i);
            }

            for (int v=0; v<d; v++)
            {
                for (int i=0; i<d; i++)
                {
                    mfem::real_t term1 = 0.;
                    mfem::real_t term2 = 0.;
                    mfem::real_t term3 = (b1_dev(p,e)+g1_dev(p,e))*invJ(v,i)*div;
                    for (int j=0; j<d; j++)
                    {
                        term1 += (b2_dev(p,e)+g2_dev(p,e))*invJ(v,j)*phi(i,j);
                        term2 += (b3_dev(p,e)+g2_dev(p,e))*invJ(v,j)*phi(j,i);
                    }
                    Q_N_dev(p,i*d+v,e) = -weight*(term1+term2+term3);
                }
            }
        }
    });

    const auto Q_N_dev_mod = mfem::Reshape(q_vec_N.Read(), numPoints, d*d, numEls);
    const auto G_dev = mfem::Reshape(maps.G.Read(), numPoints, d, nDofs);
    auto y_dev = mfem::Reshape(y.ReadWrite(), nDofs, d, numEls);

    mfem::forall_2D(numEls, d, nDofs, [=] MFEM_HOST_DEVICE (int e)
    {
        MFEM_FOREACH_THREAD(i, y, nDofs)
        {
            MFEM_FOREACH_THREAD(q, x, d)
            {
                mfem::real_t sum = 0.;
                for (int p=0; p<numPoints; p++)
                {
                    for (int m=0; m<d; m++)
                    {
                        sum += Q_N_dev_mod(p,q*d+m,e)*G_dev(p,m,i);
                    }
                }
                y_dev(i,q,e) += sum;
            }
        }
    });
}

template<int dim>
void MicromorphicBottomLeftAddMultPA(const int nDofs, const mfem::FiniteElementSpace& trial_fespace,
                                        const mfem::CoefficientVector& b1, const mfem::CoefficientVector& b2,
                                        const mfem::CoefficientVector& b3, const mfem::CoefficientVector& g1,
                                        const mfem::CoefficientVector& g2, const mfem::GeometricFactors& geom, 
                                        const mfem::DofToQuad& maps, mfem::QuadratureFunction& q_vec_D, 
                                        const mfem::Vector& x, mfem::Vector& y)
{
    static constexpr int d = dim;
    const auto &ir = q_vec_D.GetIntRule(0); // Assumes all elements are the same
    const int numPoints = ir.GetNPoints();
    const int numEls = trial_fespace.GetNE();

    const mfem::QuadratureInterpolator *QuadInterp = trial_fespace.GetQuadratureInterpolator(ir);
    QuadInterp->SetOutputLayout(mfem::QVectorLayout::byNODES); // Must have byNODES ordering to work
    QuadInterp->PhysDerivatives(x, q_vec_D); 

    const auto b1_dev = mfem::Reshape(b1.Read(), numPoints, numEls);
    const auto b2_dev = mfem::Reshape(b2.Read(), numPoints, numEls);
    const auto b3_dev = mfem::Reshape(b3.Read(), numPoints, numEls);
    const auto g1_dev = mfem::Reshape(g1.Read(), numPoints, numEls);
    const auto g2_dev = mfem::Reshape(g2.Read(), numPoints, numEls);

    const auto J_dev = mfem::Reshape(geom.J.Read(), numPoints, d, d, numEls);
    auto Q_D_dev = mfem::Reshape(q_vec_D.ReadWrite(), numPoints, d, d, numEls);
    const mfem::real_t* ipWeights_dev = ir.GetWeights().Read();

    mfem::forall_2D(numEls, numPoints, 1, [=] MFEM_HOST_DEVICE (int e)
    {
        MFEM_FOREACH_THREAD(p, x, numPoints)
        {
            auto invJ = mfem::internal::make_tensor<d, d>([&](int i, int j) {return J_dev(p,i,j,e);});
            const mfem::real_t weight = ipWeights_dev[p] * mfem::internal::det(invJ);
            
            mfem::internal::tensor<mfem::real_t, d, d> grad_u;
            for (int i=0; i<d; i++)
            {
                for (int j=0; j<d; j++)
                {
                    grad_u(i,j) = Q_D_dev(p,i,j,e);
                }
            }

            mfem::real_t div = 0.;
            for (int i=0; i<d; i++)
            {
                div += grad_u(i,i);
            }

            // Note no inverse jacobian is needed
            for (int i=0; i<d; i++)
            {
                for (int j=0; j<d; j++)
                {
                    mfem::real_t term1 = (b2_dev(p,e)+g2_dev(p,e))*grad_u(i,j);
                    mfem::real_t term2 = (b3_dev(p,e)+g2_dev(p,e))*grad_u(j,i);
                    mfem::real_t term3 = (b1_dev(p,e)+g1_dev(p,e))*div*(i==j);
                    Q_D_dev(p,i,j,e) = -weight*(term1+term2+term3);
                }
            }
        }
    });

    const auto Q_D_dev_mod = mfem::Reshape(q_vec_D.Read(), numPoints, d*d, numEls);
    const auto B_dev = mfem::Reshape(maps.B.Read(), numPoints, nDofs);
    auto y_dev = mfem::Reshape(y.ReadWrite(), nDofs, d*d, numEls);

    mfem::forall_2D(numEls, d*d, nDofs, [=] MFEM_HOST_DEVICE (int e)
    {
        MFEM_FOREACH_THREAD(i, y, nDofs)
        {
            MFEM_FOREACH_THREAD(q, x, d*d)
            {
                mfem::real_t sum = 0.;
                for (int p=0; p<numPoints; p++ )
                {
                    sum += Q_D_dev_mod(p,q,e)*B_dev(p,i);
                }
                y_dev(i,q,e) += sum;
            }
        }
    });
}

template<int dim>
void MicromorphicBottomRightAddMultPA(const int nDofs, const mfem::FiniteElementSpace& trial_fespace,
                                        const mfem::CoefficientVector& b1, const mfem::CoefficientVector& b2,
                                        const mfem::CoefficientVector& b3, const mfem::CoefficientVector& A1,
                                        const mfem::CoefficientVector& A2, const mfem::CoefficientVector& A3,
                                        const mfem::CoefficientVector& A4, const mfem::CoefficientVector& A5,
                                        const mfem::CoefficientVector& A8, const mfem::CoefficientVector& A10,
                                        const mfem::CoefficientVector& A11, const mfem::CoefficientVector& A13,
                                        const mfem::CoefficientVector& A14, const mfem::CoefficientVector& A15,
                                        const mfem::GeometricFactors& geom, const mfem::DofToQuad& maps, 
                                        mfem::QuadratureFunction& q_vec_D, mfem::QuadratureFunction& q_vec_N,
                                        const mfem::Vector& x, mfem::Vector& y)
{
    static constexpr int d = dim;
    const auto &ir = q_vec_D.GetIntRule(0); // Assumes all elements are the same
    const int numPoints = ir.GetNPoints();
    const int numEls = trial_fespace.GetNE();
    
    const mfem::QuadratureInterpolator *QuadInterp = trial_fespace.GetQuadratureInterpolator(ir);
    QuadInterp->SetOutputLayout(mfem::QVectorLayout::byNODES); // Must have byNODES ordering to work
    QuadInterp->PhysDerivatives(x, q_vec_D);
    QuadInterp->Values(x, q_vec_N);
    
    const auto b1_dev = mfem::Reshape(b1.Read(), numPoints, numEls);
    const auto b2_dev = mfem::Reshape(b2.Read(), numPoints, numEls);
    const auto b3_dev = mfem::Reshape(b3.Read(), numPoints, numEls);
    const auto A1_dev = mfem::Reshape(A1.Read(), numPoints, numEls);
    const auto A2_dev = mfem::Reshape(A2.Read(), numPoints, numEls);
    const auto A3_dev = mfem::Reshape(A3.Read(), numPoints, numEls);
    const auto A4_dev = mfem::Reshape(A4.Read(), numPoints, numEls);
    const auto A5_dev = mfem::Reshape(A5.Read(), numPoints, numEls);
    const auto A8_dev = mfem::Reshape(A8.Read(), numPoints, numEls);
    const auto A10_dev = mfem::Reshape(A10.Read(), numPoints, numEls);
    const auto A11_dev = mfem::Reshape(A11.Read(), numPoints, numEls);
    const auto A13_dev = mfem::Reshape(A13.Read(), numPoints, numEls);
    const auto A14_dev = mfem::Reshape(A14.Read(), numPoints, numEls);
    const auto A15_dev = mfem::Reshape(A15.Read(), numPoints, numEls);
    
    const auto J_dev = mfem::Reshape(geom.J.Read(), numPoints, d, d, numEls);
    auto Q_D_dev = mfem::Reshape(q_vec_D.ReadWrite(), numPoints, d*d, d, numEls);
    auto Q_N_dev = mfem::Reshape(q_vec_N.ReadWrite(), numPoints, d*d, numEls);
    const mfem::real_t* ipWeights_dev = ir.GetWeights().Read();

    mfem::forall_2D(numEls, numPoints, 1, [=] MFEM_HOST_DEVICE (int e)
    {
        MFEM_FOREACH_THREAD(p, x, numPoints)
        {
            auto invJ = mfem::internal::inv(mfem::internal::make_tensor<d, d>([&](int i, int j) {return J_dev(p,i,j,e);}));
            const mfem::real_t weight = ipWeights_dev[p] / mfem::internal::det(invJ);

            mfem::internal::tensor<mfem::real_t, d*d, d> grad_phi;
            for (int i=0; i<d; i++)
            {
                for (int j=0; j<d; j++)
                {
                    for (int k=0; k<d; k++)
                    {
                        grad_phi(i*d+j,k) = Q_D_dev(p,i*d+j,k,e);
                    }
                }
            }

            mfem::internal::tensor<mfem::real_t, d> div1, div2, div3;
            for (int i=0; i<d; i++)
            {
                div1(i) = 0.;
                div2(i) = 0.;
                div3(i) = 0.;
                for (int j=0; j<d; j++)
                {
                    div1(i) += grad_phi(i*d+j,j);
                    div2(i) += grad_phi(j*d+i,j);
                    div3(i) += grad_phi(j*d+j,i);
                }
            }

            for (int v=0; v<d; v++)
            {
                for (int i=0; i<d; i++)
                {
                    for (int j=0; j<d; j++)
                    {
                        mfem::real_t term1 = 0.;
                        mfem::real_t term2 = 0.;
                        mfem::real_t term3 = 0.;
                        mfem::real_t term4 = 0.;
                        mfem::real_t term5 = 0.;
                        mfem::real_t term6 = 0.;
                        mfem::real_t term7 = 0.;
                        mfem::real_t term8 = 0.;
                        mfem::real_t term9 = 0.;
                        mfem::real_t term10 = 0.;
                        mfem::real_t term11 = 0.;

                        for (int k=0; k<d; k++)
                        {
                            term1 += A1_dev(p,e)*invJ(v,k)*(div1(k)*(i==j)+div3(i)*(j==k));
                            term2 += A2_dev(p,e)*invJ(v,k)*(div3(j)*(i==k)+div2(k)*(i==j));
                            term3 += A3_dev(p,e)*invJ(v,k)*div3(k)*(i==j);
                            term4 += A4_dev(p,e)*invJ(v,k)*div1(i)*(j==k);
                            term5 += A5_dev(p,e)*invJ(v,k)*(div2(i)*(j==k)+div1(j)*(i==k));
                            term6 += A8_dev(p,e)*invJ(v,k)*div2(j)*(i==k);
                            term7 += A10_dev(p,e)*invJ(v,k)*grad_phi(i*d+j,k);
                            term8 += A11_dev(p,e)*invJ(v,k)*(grad_phi(j*d+k,i)+grad_phi(k*d+i,j));
                            term9 += A13_dev(p,e)*invJ(v,k)*grad_phi(i*d+k,j);
                            term10 += A14_dev(p,e)*invJ(v,k)*grad_phi(j*d+i,k);
                            term11 += A15_dev(p,e)*invJ(v,k)*grad_phi(k*d+j,i);
                        }
                        Q_D_dev(p,i*d+j,v,e) = weight*(term1+term2+term3+term4+term5+term6+term7+term8+term9+term10+term11);
                    }
                }
            }

            mfem::internal::tensor<mfem::real_t, d, d> phi;
            for (int i=0; i<d; i++)
            {
                for (int j=0; j<d; j++)
                {
                    phi(i,j) = Q_N_dev(p,i*d+j,e);
                }
            }

            mfem::real_t div = 0.;
            for (int i=0; i<d; i++)
            {
                div += phi(i,i);
            }

            for (int i=0; i<d; i++)
            {
                for (int j=0; j<d; j++)
                {
                    Q_N_dev(p,i*d+j,e) = weight*(b1_dev(p,e)*div*(i==j)+b2_dev(p,e)*phi(i,j)+b3_dev(p,e)*phi(j,i));
                }
            }
        }
    });

    const auto Q_D_dev_mod = mfem::Reshape(q_vec_D.Read(), numPoints, d*d, d, numEls);
    const auto Q_N_dev_mod = mfem::Reshape(q_vec_N.Read(), numPoints, d*d, numEls);
    const auto G_dev = mfem::Reshape(maps.G.Read(), numPoints, d, nDofs);
    const auto B_dev = mfem::Reshape(maps.B.Read(), numPoints, nDofs);
    auto y_dev = mfem::Reshape(y.ReadWrite(), nDofs, d*d, numEls);
    
    mfem::forall_2D(numEls, d*d, nDofs, [=] MFEM_HOST_DEVICE (int e)
    {
        MFEM_FOREACH_THREAD(i, y, nDofs)
        {
            MFEM_FOREACH_THREAD(q, x, d*d)
            {
                mfem::real_t sum = 0.;
                for (int p=0; p<numPoints; p++)
                {
                    for (int m=0; m<d; m++)
                    {
                        sum += Q_D_dev_mod(p,q,m,e)*G_dev(p,m,i);
                    }
                    sum += Q_N_dev_mod(p,q,e)*B_dev(p,i);
                }
                y_dev(i,q,e) += sum;
            }
        }
    });
}

template<int dim>
void MicromorphicTopLeftAssembleDiagonalPA(const int nDofs, const mfem::CoefficientVector& Lambda, 
                                            const mfem::CoefficientVector& Mu, const mfem::CoefficientVector& b1, 
                                            const mfem::CoefficientVector& b2, const mfem::CoefficientVector& b3, 
                                            const mfem::CoefficientVector& g1, const mfem::CoefficientVector& g2,
                                            const mfem::GeometricFactors& geom, const mfem::DofToQuad& maps, 
                                            mfem::QuadratureFunction& q_vec_D, mfem::Vector& diag)
{
    static constexpr int d = dim;
    const auto &ir = q_vec_D.GetIntRule(0); // Assumes all elements are the same
    const int numPoints = ir.GetNPoints();
    const int numEls = Lambda.Size()/numPoints;
    
    const auto Lambda_dev = mfem::Reshape(Lambda.Read(), numPoints, numEls);
    const auto Mu_dev = mfem::Reshape(Mu.Read(), numPoints, numEls);
    const auto b1_dev = mfem::Reshape(b1.Read(), numPoints, numEls);
    const auto b2_dev = mfem::Reshape(b2.Read(), numPoints, numEls);
    const auto b3_dev = mfem::Reshape(b3.Read(), numPoints, numEls);
    const auto g1_dev = mfem::Reshape(g1.Read(), numPoints, numEls);
    const auto g2_dev = mfem::Reshape(g2.Read(), numPoints, numEls);
    
    const auto J_dev = mfem::Reshape(geom.J.Read(), numPoints, d, d, numEls);
    auto Q_D_dev = mfem::Reshape(q_vec_D.ReadWrite(), numPoints, d, d, d, numEls);
    const mfem::real_t *ipWeights_dev = ir.GetWeights().Read();

    mfem::forall_2D(numEls, numPoints, 1, [=] MFEM_HOST_DEVICE (int e)
    {
        MFEM_FOREACH_THREAD(p, x,numPoints)
        {
            auto invJ = mfem::internal::inv(mfem::internal::make_tensor<d, d>([&](int i, int j) {return J_dev(p, i, j, e);}));
            const mfem::real_t weight = ipWeights_dev[p] / mfem::internal::det(invJ);

            for (int v=0; v<d; v++)
            {
                for (int w=0; w<d; w++)
                {
                    for(int i=0; i<d; i++)
                    {
                        mfem::real_t term1 = 0.;
                        mfem::real_t term2 = 0.;
                        mfem::real_t term3 = (Lambda_dev(p,e)+b1_dev(p,e)+2.*g1_dev(p,e))*invJ(v,i)*invJ(w,i);

                        for (int j=0; j<d; j++)
                        {
                            term1 += (Mu_dev(p,e)+b2_dev(p,e)+2.*g2_dev(p,e))*invJ(v,j)*invJ(w,j);
                            term2 += (Mu_dev(p,e)+b3_dev(p,e)+2.*g2_dev(p,e))*invJ(v,j)*invJ(w,i)*(i==j);
                        }
                        Q_D_dev(p,v,w,i,e) = weight*(term1+term2+term3);
                    }
                }
            }
        }
    });

   const auto Q_D_dev_mod = mfem::Reshape(q_vec_D.Read(), numPoints, d, d, d, numEls);
   auto diagdev = mfem::Reshape(diag.Write(), nDofs, d, numEls);
   const auto G_dev = mfem::Reshape(maps.G.Read(), numPoints, d, nDofs);
   
   mfem::forall_2D(numEls, d, nDofs, [=] MFEM_HOST_DEVICE (int e)
   {
      MFEM_FOREACH_THREAD(i, y, nDofs)
      {
         MFEM_FOREACH_THREAD(q, x, d)
         {
            mfem::real_t sum = 0.;
            for (int n=0; n<d; n++)
            {
               for (int m=0; m<d; m++)
               {
                  for (int p=0; p<numPoints; p++)
                  {
                     sum += Q_D_dev_mod(p,m,n,q,e)*G_dev(p,m,i)*G_dev(p,n,i);
                  }
               }
            }
            diagdev(i,q,e) = sum;
         }
      }
   });
}

template<int dim>
void MicromorphicBottomRightAssembleDiagonalPA(const int nDofs, const mfem::CoefficientVector& b1, 
                                                const mfem::CoefficientVector& b2, const mfem::CoefficientVector& b3, 
                                                const mfem::CoefficientVector& A1, const mfem::CoefficientVector& A2, 
                                                const mfem::CoefficientVector& A3, const mfem::CoefficientVector& A4, 
                                                const mfem::CoefficientVector& A5, const mfem::CoefficientVector& A8, 
                                                const mfem::CoefficientVector& A10, const mfem::CoefficientVector& A11, 
                                                const mfem::CoefficientVector& A13, const mfem::CoefficientVector& A14, 
                                                const mfem::CoefficientVector& A15, const mfem::GeometricFactors& geom,
                                                const mfem::DofToQuad& maps, mfem::QuadratureFunction& q_vec_D, 
                                                mfem::QuadratureFunction& q_vec_N, mfem::Vector& diag)
{
    static constexpr int d = dim;
    const auto &ir = q_vec_D.GetIntRule(0); // Assumes all elements are the same
    const int numPoints = ir.GetNPoints();
    const int numEls = b1.Size()/numPoints;

    const auto b1_dev = mfem::Reshape(b1.Read(), numPoints, numEls);
    const auto b2_dev = mfem::Reshape(b2.Read(), numPoints, numEls);
    const auto b3_dev = mfem::Reshape(b3.Read(), numPoints, numEls);
    const auto A1_dev = mfem::Reshape(A1.Read(), numPoints, numEls);
    const auto A2_dev = mfem::Reshape(A2.Read(), numPoints, numEls);
    const auto A3_dev = mfem::Reshape(A3.Read(), numPoints, numEls);
    const auto A4_dev = mfem::Reshape(A4.Read(), numPoints, numEls);
    const auto A5_dev = mfem::Reshape(A5.Read(), numPoints, numEls);
    const auto A8_dev = mfem::Reshape(A8.Read(), numPoints, numEls);
    const auto A10_dev = mfem::Reshape(A10.Read(), numPoints, numEls);
    const auto A11_dev = mfem::Reshape(A11.Read(), numPoints, numEls);
    const auto A13_dev = mfem::Reshape(A13.Read(), numPoints, numEls);
    const auto A14_dev = mfem::Reshape(A14.Read(), numPoints, numEls);
    const auto A15_dev = mfem::Reshape(A15.Read(), numPoints, numEls);
    
    const auto J_dev = mfem::Reshape(geom.J.Read(), numPoints, d, d, numEls);
    auto Q_D_dev = mfem::Reshape(q_vec_D.ReadWrite(), numPoints, d, d, d*d, numEls);
    auto Q_N_dev = mfem::Reshape(q_vec_N.ReadWrite(), numPoints, d*d, numEls);
    const mfem::real_t *ipWeights_dev = ir.GetWeights().Read();
   
    mfem::forall_2D(numEls, numPoints, 1, [=] MFEM_HOST_DEVICE (int e)
    {
        MFEM_FOREACH_THREAD(p, x, numPoints)
        {
            auto invJ = mfem::internal::inv(mfem::internal::make_tensor<d, d>([&](int i, int j) {return J_dev(p, i, j, e);}));
            const mfem::real_t weight = ipWeights_dev[p] / mfem::internal::det(invJ);

            for (int v=0; v<d; v++)
            {
                for (int w=0; w<d; w++)
                {
                    for (int i=0; i<d; i++)
                    {
                        for (int j=0; j<d; j++)
                        {
                            mfem::real_t term1 = 0.;
                            mfem::real_t term2 = 0.;
                            mfem::real_t term3 = 0.;
                            mfem::real_t term4 = 0.;
                            mfem::real_t term5 = 0.;
                            mfem::real_t term6 = 0.;
                            mfem::real_t term7 = 0.;
                            mfem::real_t term8 = 0.;
                            mfem::real_t term9 = 0.;
                            mfem::real_t term10 = 0.;
                            mfem::real_t term11 = 0.;

                            for (int k=0; k<d; k++)
                            {
                                for (int z=0; z<d; z++) // z used instead of p in formulation
                                {
                                    term1 += A1_dev(p,e)*invJ(v,k)*invJ(w,z)*(i==k)*(j==z)*(i==j);
                                    term1 += A1_dev(p,e)*invJ(v,k)*invJ(w,i)*(i==z)*(j==z)*(j==k);
                                    term2 += A2_dev(p,e)*invJ(v,k)*invJ(w,j)*(i==z)*(j==z)*(i==k);
                                    term2 += A2_dev(p,e)*invJ(v,k)*invJ(w,z)*(i==z)*(j==k)*(i==j);
                                    term3 += A3_dev(p,e)*invJ(v,k)*invJ(w,k)*(i==z)*(j==z)*(i==j);
                                    term4 += A4_dev(p,e)*invJ(v,k)*invJ(w,z)*(z==j)*(j==k);
                                    term5 += A5_dev(p,e)*invJ(v,k)*invJ(w,z)*(i==z)*(i==j)*(j==k);
                                    term5 += A5_dev(p,e)*invJ(v,k)*invJ(w,z)*(i==j)*(j==z)*(i==k);
                                    term6 += A8_dev(p,e)*invJ(v,k)*invJ(w,z)*(i==z)*(i==k);
                                }
                                term7 += A10_dev(p,e)*invJ(v,k)*invJ(w,k);
                                term8 += A11_dev(p,e)*invJ(v,k)*invJ(w,i)*(i==j)*(j==k);
                                term8 += A11_dev(p,e)*invJ(v,k)*invJ(w,j)*(i==k)*(j==i);
                                term9 += A13_dev(p,e)*invJ(v,k)*invJ(w,j)*(k==j);
                                term10 += A14_dev(p,e)*invJ(v,k)*invJ(w,k)*(i==j); 
                                term11 += A15_dev(p,e)*invJ(v,k)*invJ(w,i)*(i==k);
                            }
                            Q_D_dev(p,v,w,i*d+j,e) = weight*(term1+term2+term3+term4+term5+term6+term7+term8+term9+term10+term11);
                        }
                    }
                }
            }

            for (int i=0; i<d; i++)
            {
                for (int j=0; j<d; j++)
                {
                    Q_N_dev(p,i*d+j,e) = weight*(b1_dev(p,e)*(i==j) + b2_dev(p,e) + b3_dev(p,e)*(i==j));
                }
            }
        }
    });

    const auto Q_D_dev_mod = mfem::Reshape(q_vec_D.Read(), numPoints, d, d, d*d, numEls);
    const auto Q_N_dev_mod = mfem::Reshape(q_vec_N.Read(), numPoints, d*d, numEls);
    auto diagdev = mfem::Reshape(diag.Write(), nDofs, d*d, numEls);
    const auto G_dev = mfem::Reshape(maps.G.Read(), numPoints, d, nDofs);
    const auto B_dev = mfem::Reshape(maps.B.Read(), numPoints, nDofs);
    
    mfem::forall_2D(numEls, d*d, nDofs, [=] MFEM_HOST_DEVICE (int e)
    {
        MFEM_FOREACH_THREAD(i, y, nDofs)
        {
            MFEM_FOREACH_THREAD(q, x, d*d)
            {
                mfem::real_t sum = 0.;
                for (int p=0; p<numPoints; p++ )
                {
                    for (int n=0; n<d; n++)
                    {
                        for (int m=0; m<d; m++)
                        {
                            sum += Q_D_dev_mod(p,m,n,q,e)*G_dev(p,m,i)*G_dev(p,n,i);
                        }
                    }
                    sum += Q_N_dev_mod(p,q,e)*B_dev(p,i)*B_dev(p,i);
                }
                diagdev(i,q,e) = sum;
            }
        }
    });
}
#endif
