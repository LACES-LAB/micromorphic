#ifndef MICROMORPHIC_PARTIAL_ASSEMBLY_KERNELS_HPP
#define MICROMORPHIC_PARTIAL_ASSEMBLY_KERNELS_HPP

#include "mfem.hpp"
#include "mfem/general/forall.hpp"
#include "mfem/linalg/tensor.hpp"

// NOTE: all arrays that will be copied to GPU are marked with _dev

template<int dim>
void MicromorphicTopLeftAddMultPA(const int nDofs, const mfem::FiniteElementSpace& trial_fespace,
                                    const mfem::CoefficientVector& Lambda, const mfem::CoefficientVector& Mu,
                                    const mfem::CoefficientVector& b_1, const mfem::CoefficientVector& b_2,
                                    const mfem::CoefficientVector& b_3, const mfem::CoefficientVector& g_1,
                                    const mfem::CoefficientVector& g_2, const mfem::GeometricFactors& geom, 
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
    const auto b_1_dev = mfem::Reshape(b_1.Read(), numPoints, numEls);
    const auto b_2_dev = mfem::Reshape(b_2.Read(), numPoints, numEls);
    const auto b_3_dev = mfem::Reshape(b_3.Read(), numPoints, numEls);
    const auto g_1_dev = mfem::Reshape(g_1.Read(), numPoints, numEls);
    const auto g_2_dev = mfem::Reshape(g_2.Read(), numPoints, numEls);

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
                    mfem::real_t term3 = (Lambda_dev(p,e)+b_1_dev(p,e)+2.*g_1_dev(p,e))*invJ(i,v)*div;
                    for (int j=0; j<d; j++)
                    {
                        term1 += (Mu_dev(p,e)+b_2_dev(p,e)+2.*g_2_dev(p,e))*invJ(j,v)*grad_u(i,j); 
                        term2 += (Mu_dev(p,e)+b_3_dev(p,e)+2.*g_2_dev(p,e))*invJ(j,v)*grad_u(j,i);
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
                for (int m = 0; m<d; m++)
                {
                    for (int p=0; p<numPoints; p++)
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
                                    const mfem::CoefficientVector& b_1, const mfem::CoefficientVector& b_2,
                                    const mfem::CoefficientVector& b_3, const mfem::CoefficientVector& g_1,
                                    const mfem::CoefficientVector& g_2, const mfem::GeometricFactors& geom, 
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

    const auto b_1_dev = mfem::Reshape(b_1.Read(), numPoints, numEls);
    const auto b_2_dev = mfem::Reshape(b_2.Read(), numPoints, numEls);
    const auto b_3_dev = mfem::Reshape(b_3.Read(), numPoints, numEls);
    const auto g_1_dev = mfem::Reshape(g_1.Read(), numPoints, numEls);
    const auto g_2_dev = mfem::Reshape(g_2.Read(), numPoints, numEls);
    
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
                    phi(i,j) = Q_N_dev(p,d*i+j,e);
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
                    mfem::real_t term3 = (b_1_dev(p,e)+g_1_dev(p,e))*invJ(i,v)*div;
                    for (int j=0; j<d; j++)
                    {
                        term1 += (b_2_dev(p,e)+g_2_dev(p,e))*invJ(j,v)*phi(i,j);
                        term2 += (b_3_dev(p,e)+g_2_dev(p,e))*invJ(j,v)*phi(j,i);
                    }
                    Q_N_dev(p,v*d+i,e) = -weight*(term1+term2+term3);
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
                for (int m = 0; m<d; m++)
                {
                    for (int p=0; p<numPoints; p++)
                    {
                        sum += Q_N_dev_mod(p,m*d+q,e)*G_dev(p,m,i);
                    }
                }
                y_dev(i,q,e) += sum;
            }
        }
    });
}

template<int dim>
void MicromorphicBottomLeftAddMultPA(const int nDofs, const mfem::FiniteElementSpace& trial_fespace,
                                        const mfem::CoefficientVector& b_1, const mfem::CoefficientVector& b_2,
                                        const mfem::CoefficientVector& b_3, const mfem::CoefficientVector& g_1,
                                        const mfem::CoefficientVector& g_2, const mfem::GeometricFactors& geom, 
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

    const auto b_1_dev = mfem::Reshape(b_1.Read(), numPoints, numEls);
    const auto b_2_dev = mfem::Reshape(b_2.Read(), numPoints, numEls);
    const auto b_3_dev = mfem::Reshape(b_3.Read(), numPoints, numEls);
    const auto g_1_dev = mfem::Reshape(g_1.Read(), numPoints, numEls);
    const auto g_2_dev = mfem::Reshape(g_2.Read(), numPoints, numEls);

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
            for (int j=0; j<d; j++)
            {
                for (int i=0; i<d; i++)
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
                    mfem::real_t term1 = (b_2_dev(p,e)+g_2_dev(p,e))*grad_u(i,j);
                    mfem::real_t term2 = (b_3_dev(p,e)+g_2_dev(p,e))*grad_u(j,i);
                    mfem::real_t term3 = (b_1_dev(p,e)+g_1_dev(p,e))*div*(i==j);
                    Q_D_dev(p,i,j,e) = -weight*(term1+term2+term3);
                }
            }
        }
    });

    const auto Q_D_dev_mod = mfem::Reshape(q_vec_D.Read(), numPoints, d*d, numEls);
    const auto B_dev = mfem::Reshape(maps.B.Read(), numPoints, nDofs);
    auto y_dev = mfem::Reshape(y.ReadWrite(), nDofs, d*d, numEls);

    mfem::forall_2D(numEls, d, nDofs, [=] MFEM_HOST_DEVICE (int e)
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
                                        const mfem::CoefficientVector& b_1, const mfem::CoefficientVector& b_2,
                                        const mfem::CoefficientVector& b_3, const mfem::CoefficientVector& A_1,
                                        const mfem::CoefficientVector& A_2, const mfem::CoefficientVector& A_3,
                                        const mfem::CoefficientVector& A_4, const mfem::CoefficientVector& A_5,
                                        const mfem::CoefficientVector& A_8, const mfem::CoefficientVector& A_10,
                                        const mfem::CoefficientVector& A_11, const mfem::CoefficientVector& A_13,
                                        const mfem::CoefficientVector& A_14, const mfem::CoefficientVector& A_15,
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
    
    const auto b_1_dev = mfem::Reshape(b_1.Read(), numPoints, numEls);
    const auto b_2_dev = mfem::Reshape(b_2.Read(), numPoints, numEls);
    const auto b_3_dev = mfem::Reshape(b_3.Read(), numPoints, numEls);
    const auto A_1_dev = mfem::Reshape(A_1.Read(), numPoints, numEls);
    const auto A_2_dev = mfem::Reshape(A_2.Read(), numPoints, numEls);
    const auto A_3_dev = mfem::Reshape(A_3.Read(), numPoints, numEls);
    const auto A_4_dev = mfem::Reshape(A_4.Read(), numPoints, numEls);
    const auto A_5_dev = mfem::Reshape(A_5.Read(), numPoints, numEls);
    const auto A_8_dev = mfem::Reshape(A_8.Read(), numPoints, numEls);
    const auto A_10_dev = mfem::Reshape(A_10.Read(), numPoints, numEls);
    const auto A_11_dev = mfem::Reshape(A_11.Read(), numPoints, numEls);
    const auto A_13_dev = mfem::Reshape(A_13.Read(), numPoints, numEls);
    const auto A_14_dev = mfem::Reshape(A_14.Read(), numPoints, numEls);
    const auto A_15_dev = mfem::Reshape(A_15.Read(), numPoints, numEls);
    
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
                            term1 += A_1_dev(p,e)*invJ(k,v)*(div1(k)*(i==j)+div3(i)*(j==k));
                            term2 += A_2_dev(p,e)*invJ(k,v)*(div3(j)*(i==k)+div2(k)*(i==j));
                            term3 += A_3_dev(p,e)*invJ(k,v)*div3(k)*(i==j);
                            term4 += A_4_dev(p,e)*invJ(k,v)*div1(i)*(j==k);
                            term5 += A_5_dev(p,e)*invJ(k,v)*(div2(i)*(j==k)+div1(j)*(i==k));
                            term6 += A_8_dev(p,e)*invJ(k,v)*div2(j)*(i==k);
                            term7 += A_10_dev(p,e)*invJ(k,v)*grad_phi(i*d+j,k);
                            term8 += A_11_dev(p,e)*invJ(k,v)*(grad_phi(j*d+k,i)+grad_phi(k*d+i,j));
                            term9 += A_13_dev(p,e)*invJ(k,v)*grad_phi(i*d+k,j);
                            term10 += A_14_dev(p,e)*invJ(k,v)*grad_phi(j*d+i,k);
                            term11 += A_15_dev(p,e)*invJ(k,v)*grad_phi(k*d+j,i);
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
                    Q_N_dev(p,i*d+j,e) = weight*(b_1_dev(p,e)*div*(i==j)+b_2_dev(p,e)*phi(i,j)+b_3_dev(p,e)*phi(j,i));
                }
            }
        }
    });

    const auto Q_D_dev_mod = mfem::Reshape(q_vec_D.Read(), numPoints, d*d, d, numEls);
    const auto Q_N_dev_mod = mfem::Reshape(q_vec_N.Read(), numPoints, d*d, numEls);
    const auto G_dev = mfem::Reshape(maps.G.Read(), numPoints, d, nDofs);
    const auto B_dev = mfem::Reshape(maps.B.Read(), numPoints, nDofs);
    auto y_dev = mfem::Reshape(y.ReadWrite(), nDofs, d*d, numEls);
    
    mfem::forall_2D(numEls, d, nDofs, [=] MFEM_HOST_DEVICE (int e)
    {
        MFEM_FOREACH_THREAD(i, y, nDofs)
        {
            MFEM_FOREACH_THREAD(q, x, d*d)
            {
                mfem::real_t sum = 0., sum2 = 0.;
                for (int p=0; p<numPoints; p++)
                {
                    for (int m=0; m<d; m++)
                    {
                        sum += Q_D_dev_mod(p,q,m,e)*G_dev(p,m,i);
                    }
                    sum2 += Q_N_dev_mod(p,q,e)*B_dev(p,i);
                }
                y_dev(i,q,e) += sum + sum2;
            }
        }
    });
}

template<int dim>
void MicromorphicTopLeftAssembleDiagonalPA(const int nDofs, const mfem::CoefficientVector& Lambda, 
                                            const mfem::CoefficientVector& Mu, const mfem::CoefficientVector& b_1, 
                                            const mfem::CoefficientVector& b_2, const mfem::CoefficientVector& b_3, 
                                            const mfem::CoefficientVector& g_1, const mfem::CoefficientVector& g_2,
                                            const mfem::GeometricFactors &geom, const mfem::DofToQuad &maps, 
                                            mfem::QuadratureFunction &q_vec_D, mfem::Vector &diag)
{
    static constexpr int d = dim;
    const auto &ir = q_vec_D.GetIntRule(0); // Assumes all elements are the same
    const int numPoints = ir.GetNPoints();
    const int numEls = Lambda.Size()/numPoints;
    
    const auto Lambda_dev = mfem::Reshape(Lambda.Read(), numPoints, numEls);
    const auto Mu_dev = mfem::Reshape(Mu.Read(), numPoints, numEls);
    const auto b_1_dev = mfem::Reshape(b_1.Read(), numPoints, numEls);
    const auto b_2_dev = mfem::Reshape(b_2.Read(), numPoints, numEls);
    const auto b_3_dev = mfem::Reshape(b_3.Read(), numPoints, numEls);
    const auto g_1_dev = mfem::Reshape(g_1.Read(), numPoints, numEls);
    const auto g_2_dev = mfem::Reshape(g_2.Read(), numPoints, numEls);
    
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
                        mfem::real_t term3 = (Lambda_dev(p,e)+b_1_dev(p,e)+2.*g_1_dev(p,e))*invJ(i,v)*invJ(i,w);

                        for (int j=0; j<d; j++)
                        {
                            term1 += (Mu_dev(p,e)+b_2_dev(p,e)+2.*g_2_dev(p,e))*invJ(j,v)*invJ(j,w);
                            term2 += (Mu_dev(p,e)+b_3_dev(p,e)+2.*g_2_dev(p,e))*(j,v)*(i==j)*invJ(i,w);
                        }
                        Q_D_dev(p,v,w,i,e) = weight*(term1+term2+term3);
                    }
                }
            }
        }
    });

   const auto Q_D_dev_mod = mfem::Reshape(q_vec_D.Read(), numPoints, d, d, d, numEls);
   auto diag_dev = mfem::Reshape(diag.Write(), nDofs, d, numEls);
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
            diag_dev(i,q,e) = sum;
         }
      }
   });
}

template<int dim>
void MicromorphicBottomRightAssembleDiagonalPA(const int nDofs, const mfem::CoefficientVector& b_1, 
                                                const mfem::CoefficientVector& b_2, const mfem::CoefficientVector& b_3, 
                                                const mfem::CoefficientVector& A_1, const mfem::CoefficientVector& A_2, 
                                                const mfem::CoefficientVector& A_3, const mfem::CoefficientVector& A_4, 
                                                const mfem::CoefficientVector& A_5, const mfem::CoefficientVector& A_8, 
                                                const mfem::CoefficientVector& A_10, const mfem::CoefficientVector& A_11, 
                                                const mfem::CoefficientVector& A_13, const mfem::CoefficientVector& A_14, 
                                                const mfem::CoefficientVector& A_15, const mfem::GeometricFactors &geom,
                                                const mfem::DofToQuad &maps, mfem::QuadratureFunction &q_vec_D, 
                                                mfem::QuadratureFunction &q_vec_N, mfem::Vector &diag)
{
    static constexpr int d = dim;
    const auto &ir = q_vec_D.GetIntRule(0); // Assumes all elements are the same
    const int numPoints = ir.GetNPoints();
    const int numEls = b_1.Size()/numPoints;

    const auto b_1_dev = mfem::Reshape(b_1.Read(), numPoints, numEls);
    const auto b_2_dev = mfem::Reshape(b_2.Read(), numPoints, numEls);
    const auto b_3_dev = mfem::Reshape(b_3.Read(), numPoints, numEls);
    const auto A_1_dev = mfem::Reshape(A_1.Read(), numPoints, numEls);
    const auto A_2_dev = mfem::Reshape(A_2.Read(), numPoints, numEls);
    const auto A_3_dev = mfem::Reshape(A_3.Read(), numPoints, numEls);
    const auto A_4_dev = mfem::Reshape(A_4.Read(), numPoints, numEls);
    const auto A_5_dev = mfem::Reshape(A_5.Read(), numPoints, numEls);
    const auto A_8_dev = mfem::Reshape(A_8.Read(), numPoints, numEls);
    const auto A_10_dev = mfem::Reshape(A_10.Read(), numPoints, numEls);
    const auto A_11_dev = mfem::Reshape(A_11.Read(), numPoints, numEls);
    const auto A_13_dev = mfem::Reshape(A_13.Read(), numPoints, numEls);
    const auto A_14_dev = mfem::Reshape(A_14.Read(), numPoints, numEls);
    const auto A_15_dev = mfem::Reshape(A_15.Read(), numPoints, numEls);
    
    const auto J_dev = mfem::Reshape(geom.J.Read(), numPoints, d, d, numEls);
    auto Q_D_dev = mfem::Reshape(q_vec_D.ReadWrite(), numPoints, d, d, d*d, numEls);
    auto Q_N_dev = mfem::Reshape(q_vec_N.ReadWrite(), numPoints, d*d, numEls);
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
                                    term1 += A_1_dev(p,e)*invJ(k,v)*invJ(z,w)*(i==k)*(j==z)*(i==j);
                                    term1 += A_1_dev(p,e)*invJ(k,v)*invJ(i,w)*(i==z)*(j==z)*(j==k);
                                    term2 += A_2_dev(p,e)*invJ(k,v)*invJ(j,w)*(i==z)*(j==z)*(i==k);
                                    term2 += A_2_dev(p,e)*invJ(k,v)*invJ(z,w)*(i==z)*(j==k)*(i==j);
                                    term3 += A_3_dev(p,e)*invJ(k,v)*invJ(k,w)*(i==z)*(j==z)*(i==j);
                                    term4 += A_4_dev(p,e)*invJ(k,v)*invJ(z,w)*(z==j)*(j==k);
                                    term5 += A_5_dev(p,e)*invJ(k,v)*invJ(z,w)*(i==z)*(i==j)*(j==k);
                                    term5 += A_5_dev(p,e)*invJ(k,v)*invJ(z,w)*(i==j)*(j==z)*(i==k);
                                    term6 += A_8_dev(p,e)*invJ(k,v)*invJ(z,w)*(i==z)*(i==k);
                                }
                                term7 += A_10_dev(p,e)*invJ(k,v)*invJ(k,w);
                                term8 += A_11_dev(p,e)*invJ(k,v)*invJ(i,w)*(i==j)*(j==k);
                                term8 += A_11_dev(p,e)*invJ(k,v)*invJ(j,w)*(i==k)*(j==i);
                                term9 += A_13_dev(p,e)*invJ(k,v)*invJ(j,w)*(k==j);
                                term10 += A_14_dev(p,e)*invJ(k,v)*invJ(k,w)*(i==j); 
                                term11 += A_15_dev(p,e)*invJ(k,v)*invJ(i,w)*(i==k);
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
                    Q_N_dev(p,i*d+j,e) = weight*(b_1_dev(p,e)*(i==j) + b_2_dev(p,e) + b_3_dev(p,e)*(i==j));
                }
            }
        }
    });

    const auto Q_D_dev_mod = mfem::Reshape(q_vec_D.Read(), numPoints, d, d, d*d, numEls);
    const auto Q_N_dev_mod = mfem::Reshape(q_vec_N.Read(), numPoints, d*d, numEls);
    auto diag_dev = mfem::Reshape(diag.Write(), nDofs, d*d, numEls);
    const auto G_dev = mfem::Reshape(maps.G.Read(), numPoints, d, nDofs);
    const auto B_dev = mfem::Reshape(maps.B.Read(), numPoints, nDofs);
    
    mfem::forall_2D(numEls, d, nDofs, [=] MFEM_HOST_DEVICE (int e)
    {
        MFEM_FOREACH_THREAD(i, y, nDofs)
        {
            MFEM_FOREACH_THREAD(q, x, d*d)
            {
            mfem::real_t sum = 0.;
            for (int p = 0; p < numPoints; p++ )
            {
                for (int n = 0; n < d; n++)
                {
                    for (int m = 0; m < d; m++)
                    {
                        sum += Q_D_dev_mod(p,m,n,q,e)*G_dev(p,m,i)*G_dev(p,n,i);
                    }
                }
                sum += Q_N_dev_mod(p,q,e)*B_dev(p,i)*B_dev(p,i);
            }
            diag_dev(i, q, e) = sum;
        }
        }
    });
}
#endif
