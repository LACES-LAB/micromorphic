#include "BoundaryCondition.hpp"

void BC::VerifyAndSetInputs(const int bdr_attr, const int comp)
{
    MFEM_VERIFY(bdr_attr >= 1, "Boundary attribute must be >= 1 in MFEM.");
    MFEM_VERIFY(comp >= -1, "Component must be >= -1.");
    
    bdr_attr_ = bdr_attr;
    comp_ = comp;
}

const double BC::GetValue() const 
{
    if (bc_type_ == BCType::Constant || bc_type_ == BCType::Point) {return val_;}
    else {MFEM_ABORT("Value requested for function boundary condition.");}
}

BCFunction BC::GetFunction() const 
{
    if (bc_type_ == BCType::Function) {return val_func_;}
    else {MFEM_ABORT("Function requested for constant boundary condition.");}
}

const mfem::Vector& EssentialBC::GetLocation() const
{
    if (bc_type_ == BCType::Point) {return loc_;}
    else {MFEM_ABORT("Location requested for non-point essential boundary condition.");}
}

const mfem::GridFunction& EssentialBC::GetGridFunction() const
{
    if (bc_type_ == BCType::Grid) {return *gf_;}
    else {MFEM_ABORT("GridFunction requested for non-GridFunction essential boundary condition.");}
}

DisplacementBC::DisplacementBC(const int bdr_attr, const double val, const int comp)
{
    fespace_ = 0;
    VerifyAndSetInputs(bdr_attr, comp);
    val_ = val;
    bc_type_ = BCType::Constant;
} 

DisplacementBC::DisplacementBC(const int bdr_attr, BCFunction val_func)
{
    fespace_ = 0;
    VerifyAndSetInputs(bdr_attr, -1);
    val_func_ = val_func;
    bc_type_ = BCType::Function;
}

DisplacementBC::DisplacementBC(const mfem::Vector& coords, const double val, const int comp)
{
    MFEM_VERIFY(coords.Size() == 2 || coords.Size() == 3, "Location coordinates must be 2-D or 3-D");
    MFEM_VERIFY(comp >= -1, "Essential boundary condition component must be >= -1.");

    fespace_ = 0;
    bdr_attr_ = -1; // -1 is an invalid boundary attribute in MFEM
    comp_ = comp;
    loc_ = coords;
    val_ = val;
    bc_type_ = BCType::Point;
}

using MDGBC = MicroDisplacementGradientBC;

MDGBC::MicroDisplacementGradientBC(const int bdr_attr, const double val, const int comp)
{
    fespace_ = 1;
    VerifyAndSetInputs(bdr_attr, comp);
    val_ = val;
    bc_type_ = BCType::Constant;
} 

MDGBC::MicroDisplacementGradientBC(const int bdr_attr, BCFunction val_func)
{
    fespace_ = 1;
    VerifyAndSetInputs(bdr_attr, -1);
    val_func_ = val_func;
    bc_type_ = BCType::Function;
}

MDGBC::MicroDisplacementGradientBC(const mfem::Vector& coords, const double val, const int comp)
{
    MFEM_VERIFY(coords.Size() == 2 || coords.Size() == 3, "Location coordinates must be dimension 2 or 3");
    MFEM_VERIFY(comp >= -1, "Essential boundary condition component must be >= -1.");

    fespace_ = 1;
    bdr_attr_ = -1; // -1 is an invalid boundary attribute in MFEM
    comp_ = comp;
    loc_ = coords;
    val_ = val;
    bc_type_ = BCType::Point;
}

MDGBC::MicroDisplacementGradientBC(const int bdr_attr, const mfem::GridFunction& phi)
{
    fespace_ = 1;
    bdr_attr_ = bdr_attr;
    VerifyAndSetInputs(bdr_attr, -1);
    val_ = 0.;
    gf_ = &phi;
    bc_type_ = BCType::Grid;
}

CauchyTractionBC::CauchyTractionBC(const int bdr_attr, const double val, const int comp)
{
    fespace_ = 0;
    VerifyAndSetInputs(bdr_attr, comp);
    val_ = val;
    bc_type_ = BCType::Constant;
} 

CauchyTractionBC::CauchyTractionBC(const int bdr_attr, BCFunction val_func) 
{
    fespace_ = 0;
    VerifyAndSetInputs(bdr_attr, -1);
    val_func_ = val_func;
    bc_type_ = BCType::Function;
}

DoubleTractionBC::DoubleTractionBC(const int bdr_attr, const double val, const int comp)
{
    fespace_ = 1;
    VerifyAndSetInputs(bdr_attr, comp);
    val_ = val;
    bc_type_ = BCType::Constant;
} 

DoubleTractionBC::DoubleTractionBC(const int bdr_attr, BCFunction val_func) 
{
    fespace_ = 1;
    VerifyAndSetInputs(bdr_attr, -1);
    val_func_ = val_func;
    bc_type_ = BCType::Function;
}

void SaveH1DisplacementGradient(const mfem::GridFunction& grad_u, const std::string& grad_u_result_file)
{
    auto mesh = grad_u.FESpace()->GetMesh();
    const int dim = grad_u.FESpace()->GetMesh()->SpaceDimension();

    auto fec = mfem::H1_FECollection(1, dim, mfem::BasisType::GaussLobatto);
    auto fespace = mfem::FiniteElementSpace(mesh, &fec, dim*dim);

    auto grad_u_H1 = mfem::GridFunction(&fespace);
    grad_u_H1.ProjectGridFunction(grad_u);

    std::ofstream file(grad_u_result_file);
    for (int i=0; i<grad_u_H1.Size(); i++)
    {
        file << grad_u_H1[i] << ", \n";
    }
    file.close();
}

void ReadH1DisplacementGradient(const std::string& grad_u_result_file, mfem::GridFunction& grad_u)
{
    std::ifstream file(grad_u_result_file);
    std::string line;
    int line_count = 0, i = 0;

    while (std::getline(file, line)) {line_count++;}
    MFEM_VERIFY(grad_u.Size() == line_count, "GridFunction and file must have same number of entries.");

    file.clear();
    file.seekg(0, std::ios::beg);

    while (std::getline(file, line))
    {
        grad_u[i] = std::stod(line);
        i++;
    }
}

void CalcEringenMinHelmholtzPhi(const mfem::GridFunction& grad_u, mfem::GridFunction& phi)
{
    MFEM_VERIFY(grad_u.Size() == phi.Size(), "GridFunctions must be the same size");

    const int dim = grad_u.FESpace()->GetMesh()->SpaceDimension();
    const int num_nodes = grad_u.Size()/(dim*dim);

    mfem::DenseMatrix grad_u_mat(dim), tmp1(dim), phi_mat(dim);

    for (int i=0; i<num_nodes; i++)
    {
        for (int j=0; j<dim; j++)
        {
            for (int k=0; k<dim; k++)
            {
                grad_u_mat(j,k) = grad_u[i+num_nodes*(j*dim+k)];
                tmp1(k,j) = grad_u[i+num_nodes*(j*dim+k)]; // Transposed
            }
            tmp1(j,j) += 1.;
        }

        tmp1.Invert();
        mfem::MultABt(tmp1, grad_u_mat, phi_mat);
        phi_mat *= -1.;

        for (int j=0; j<dim; j++)
        {
            for (int k=0; k<dim; k++)
            {
                phi[i+num_nodes*(j*dim+k)] = phi_mat(j,k);
            }
        }
    }
}

void CalcPhysicalMinHelmholtzPhi(const Material& material, const mfem::GridFunction& grad_u, 
                                    mfem::GridFunction& phi)
{
    auto kappa = dynamic_cast<mfem::ConstantCoefficient*>(material.GetMatProp("kappa"));
    auto nu = dynamic_cast<mfem::ConstantCoefficient*>(material.GetMatProp("nu"));

    const double ratio = kappa->constant / (nu->constant + kappa->constant);
    const double transpose_ratio = nu->constant / (nu->constant + kappa->constant);
    
    MFEM_VERIFY(grad_u.Size() == phi.Size(), "GridFunctions must be the same size");

    const int dim = grad_u.FESpace()->GetMesh()->SpaceDimension();
    const int num_nodes = grad_u.Size()/(dim*dim);

    mfem::DenseMatrix gu(dim);

    for (int node=0; node<num_nodes; node++)
    {
        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                gu(i,j) = grad_u[node+num_nodes*(i*dim+j)];
            }
        }

        for (int i=0; i<dim; i++)
        {
            for (int j=0; j<dim; j++)
            {
                phi[node+num_nodes*(i*dim+j)] = ratio*gu(i,j) + transpose_ratio*gu(j,i);
            }
        }
    }
}
