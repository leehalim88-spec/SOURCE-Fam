//---------------------------------------------------------------------------
#include "AberMain.h"
#include "AberIO.h"
#include "FieldFEM.h"
#include "FieldBIO.h"
#include "FieldCDM.h"
#include "FC_Process.h"

SubElectrode*       subele;
GeoParameters       para;
Computingparameters cpar;

const int           n_simp  = 128;
const double        eps_simp= 1.0e-3;

//---------------------------------------------------------------------------
#pragma package(smart_init)
//---------------------------------------------------------------------------
void Compute_Electrode_Defl_Field()
{
    int     n, num_ele, num_subele;
    double  capp;
    double  *p, *v;

    InputData[AI]->AF   = new AxialFieldFunction[3];

    Read_DeflElectrode_data(&num_ele);

    Set_za();

    Set_SubElectrodes(num_ele, &num_subele);

    p = new double[num_subele*num_subele+1];
    v = new double[num_subele+1];

    Set_Coefficient_P_of_Matrix_Equation(num_subele, p);

    for(n=1; n <= num_subele; ++n) v[n] = subele[n].v;

    Solve_Full_Matrix_Equation(p, v, num_subele);

    for(n=1; n <= num_subele; ++n) subele[n].sigma = v[n];

    Compute_Capacitance(num_subele, &capp);

    Compute_Axial_Ele_Def_Fields(num_subele);

    Write_Out_Axial_Def_Field_Function(InputData[AI]->AF, num_subele, capp);
}
//---------------------------------------------------------------------------
void Read_DeflElectrode_data(int *num_ele)
{
    string line2, line_i, InDataS[251];
    int i, k, num_2, num_i, num_line;
    double pi;

    pi = 4.0*atan(1.0);

    //  get the number of lines in the input file

    num_line = InputData[AI]->mesh.data_line_count;

    //  get z_range and number of intervals on axis

    line2 = InputData[AI]->mesh.data_line[1];
    num_2 = Set_Substrings(line2, InDataS);

    for(k=1; k <= num_2; ++k)
        if( !Check_Valid_Data (InDataS[k]) )
            throw Exception(": Invalid data on line 2 of input file");

    InputData[AI]->coor.z_range  = atof(InDataS[1].c_str())*1.0e-3;
    InputData[AI]->coor.nj       = atoi(InDataS[2].c_str());
    InputData[AI]->coor.symmetry = (num_2 == 3) ? atoi(InDataS[3].c_str()) : 0;

    if(InputData[AI]->coor.z_range < 0.0)
        throw Exception(": The specified axial range for computation < 0");

    if(InputData[AI]->coor.nj < 0)
        throw Exception(": The specified number of intervals for computation < 0");


    //  get the number of specified electrodes

    *num_ele = 0;
    for(i=3; i < num_line; ++i)
    {
        line_i = InputData[AI]->mesh.data_line[i];
        num_i = Set_Substrings(line_i, InDataS);
        if(num_i == 9) ++(*num_ele);
    }

    //  get the parameters of each electrode

    InputData[AI]->electrode = new DeflElectrode[*num_ele+1];

    InputData[AI]->coor.zc = -1.0e-6;
    for(i=1; i <= *num_ele; ++i)
    {
        line_i = InputData[AI]->mesh.data_line[i+2];
        Set_Substrings(line_i, InDataS);

        for(k=1; k <= 6; ++k)
            if( !Check_Valid_Data (InDataS[k]) )
                throw Exception(": Invalid data specified for Coil " + IntToStr(i));

        InputData[AI]->electrode[i].z1     = atof(InDataS[1].c_str())*1.0e-3;
        InputData[AI]->electrode[i].r1     = atof(InDataS[2].c_str())*1.0e-3;
        InputData[AI]->electrode[i].z2     = atof(InDataS[3].c_str())*1.0e-3;
        InputData[AI]->electrode[i].r2     = atof(InDataS[4].c_str())*1.0e-3;
        InputData[AI]->electrode[i].theta1 = atof(InDataS[5].c_str())*pi/180.0;
        InputData[AI]->electrode[i].theta2 = atof(InDataS[6].c_str())*pi/180.0;
        InputData[AI]->electrode[i].vdef   = atof(InDataS[7].c_str());
        InputData[AI]->electrode[i].m      = atoi(InDataS[8].c_str());
        InputData[AI]->electrode[i].n      = atoi(InDataS[9].c_str());
        if (InputData[AI]->coor.zc < InputData[AI]->electrode[i].z2) InputData[AI]->coor.zc = InputData[AI]->electrode[i].z2;
    }

    if(InputData[AI]->coor.symmetry == 0) InputData[AI]->coor.zc = 0.0;
}
//---------------------------------------------------------------------------
void Set_SubElectrodes(int num_ele, int *num_subele)
{
    int i, m, n, ne;
    double dz, dr, dth, z, r, theta;

    *num_subele = 0;
    for(i=1; i <= num_ele; ++i)
        *num_subele += InputData[AI]->electrode[i].m * InputData[AI]->electrode[i].n;

    subele = new SubElectrode[*num_subele+1];

    ne = 0;
    for(i=1; i <= num_ele; ++i)
    {
        //  set increments dz, dr and dth

        dz  = (InputData[AI]->electrode[i].z2    -InputData[AI]->electrode[i].z1)    /(double)InputData[AI]->electrode[i].m;
        dr  = (InputData[AI]->electrode[i].r2    -InputData[AI]->electrode[i].r1)    /(double)InputData[AI]->electrode[i].m;
        dth = (InputData[AI]->electrode[i].theta2-InputData[AI]->electrode[i].theta1)/(double)InputData[AI]->electrode[i].n;

        //  loop for each theta increment for subelectrode

        for(n=1; n <= InputData[AI]->electrode[i].n; ++n)
        {
            theta = InputData[AI]->electrode[i].theta1 + (double)(n-1)*dth;

            //  loop for each z and r increment

            for (m=1; m <= InputData[AI]->electrode[i].m; ++m)
            {
                z = InputData[AI]->electrode[i].z1 + (double)(m-1)*dz;
                r = InputData[AI]->electrode[i].r1 + (double)(m-1)*dr;

                //  increase the number of subelectrodes lnum by 1

                ++ne;

                //  store z, r, theta into array zrt

                subele[ne].zrt[1] = z;
                subele[ne].zrt[2] = r;
                subele[ne].zrt[3] = theta;
                subele[ne].zrt[4] = z + dz;
                subele[ne].zrt[5] = r + dr;
                subele[ne].zrt[6] = theta + dth;

                //  store def. potential vdef

                subele[ne].v = InputData[AI]->electrode[i].vdef;
            }
        }
    }
    InputData[AI]->ListBox1->Items->Add
    ("Number of sub-electrodes = "+IntToStr(*num_subele));
    InputData[AI]->ListBox1->Update();
}
//---------------------------------------------------------------------------
void Set_Coefficient_P_of_Matrix_Equation(int num_subele, double p[])
{
    int    i, k, l;
    double e0, d0, th1, th2, dz, dr, zp, zpm;

    InputData[AI]->ListBox1->Items->Add
    ("Setting up the coefficients of charge density matrix equation");
    InputData[AI]->ListBox1->Update();

    //  set some constants
    //  e0  = vacuum permittivity
    //  d0  = 1/(4*pi*e0)

    e0 = 8.854e-12;
    d0 = 1.0/(16.0*atan(1.0)*e0);

    //  loop for each subelectrode  */

    for (k = 1; k <= num_subele; ++k)
    {
        i  = -num_subele + k;

        //  set z1, r1, th1, z2, r2, th2 = vertex coordinates of subelectrode

        para.z1  = subele[k].zrt[1];
        para.r1  = subele[k].zrt[2];
        th1      = subele[k].zrt[3];
        para.z2  = subele[k].zrt[4];
        para.r2  = subele[k].zrt[5];
        th2      = subele[k].zrt[6];

        //  set z0, r0, th0 = centre coordinates of subelectrode

        para.z0  = 0.5*(para.z1 + para.z2);
        para.r0  = 0.5*(para.r1 + para.r2);
        para.th0 = 0.5*(th1     + th2);

        //  set dz, dr, dth = length, width and semi-angle of subelectrode

        dz       = para.z2 - para.z1;
        dr       = para.r2 - para.r1;
        para.dth = 0.5 *(th2-th1);

        //  set cosine and sine values of conical angle of subelectrode

        para.al   = sqrt (dz*dz + dr*dr);
        para.cosa = dz/para.al;
        para.sina = dr/para.al;

        //  loop for each point at the centre of a sunelectrode

        for (l=1; l <= num_subele; ++l)
        {
            i += num_subele;

            //  set zp, rp ,thp = centre coordinates of subelectrode in which
            //                    the coefficients p is to be calculated

            zp       = 0.5 * (subele[l].zrt[1] + subele[l].zrt[4]);
            para.rp  = 0.5 * (subele[l].zrt[2] + subele[l].zrt[5]);
            para.thp = 0.5 * (subele[l].zrt[3] + subele[l].zrt[6]);

            //  calculate coefficient p of charge density matrix

            p[i] = d0 * Compute_P_For_Four_Quadrants(zp);

            //  for the symmetrical case, calculate coefficient p
            //  from another half of electrodes

            if (InputData[AI]->coor.symmetry != 0)
            {
                zpm = InputData[AI]->coor.zc - zp;
                p[i] += d0 * Compute_P_For_Four_Quadrants(zpm);
            }
        }
    }
}
//---------------------------------------------------------------------------
double Compute_P_For_Four_Quadrants(double zp)
{
    double pi, dz1, dz2, tha, thb, thc, thd, vp;

    //  set various geometrical parameters

    pi = 4.0*atan(1.0);
    dz1     = para.z1 - zp;
    dz2     = para.z2 - zp;
    para.c1 = dz1*dz1 + para.r1*para.r1 + para.rp*para.rp;
    para.c2 = dz2*dz2 + para.r2*para.r2 + para.rp*para.rp;
    para.d1 = 2.0*para.r1*para.rp;
    para.d2 = 2.0*para.r2*para.rp;
    para.e1 = dz1*para.cosa + para.r1*para.sina;
    para.e2 = dz2*para.cosa + para.r2*para.sina;
    para.fp = para.rp*para.sina;

    //  set tha, thb, thc, thd = centre values of theta for subelectrodes
    //                           in four quadrants

    tha = para.th0;
    thb = pi - para.th0;
    thc = pi + para.th0;
    thd = -para.th0;

    // compute potential due to four electrodes in four quadrants

    vp = Compute_Potential_From_One_Subelectrode(tha, zp)
        -Compute_Potential_From_One_Subelectrode(thb, zp)
        -Compute_Potential_From_One_Subelectrode(thc, zp)
        +Compute_Potential_From_One_Subelectrode(thd, zp);

  return vp;
}
//---------------------------------------------------------------------------
double Compute_Potential_From_One_Subelectrode(double th, double zp)
{
    double th1, th2, vp, dt, dt2, s1, s2, sdt, sct;

    //  set th1, th2 = angular extents of subelectrode

    th1 = th - para.dth;
    th2 = th + para.dth;

    //  if computing point does not lie on the centre of subelectrode

    if (zp != para.z0 || para.rp != para.r0 || para.thp != th)
        vp = Simpson_Integration(function1, th1, th2);

    //  if computing point lies on the centre of subelectrode

    else
    {
        dt  = 0.5*para.dth;
        dt2 = dt*dt;
        s1  = Simpson_Integration (function2, 0.0, dt);
        s2  = 2.0*dt*(log(dt)-1.0-((((1.943436287e-7*dt2+2.939447384e-6)
             *dt2+5.039052658e-5)*dt2+1.111111111e-3)*dt2+5.555555556e-2)*dt2);
        sdt = sin(dt);
        sct = sdt*cos(dt);
        vp  = 4.0*(s1+para.rp*(-para.cosa*para.cosa*s2+para.sina*para.sina
             *(-2.0*sct*log(sdt)+dt+sct)));
    }

    return vp;
}
//---------------------------------------------------------------------------
double Simpson_Integration(double func(double x), double x1, double x2)
{
    int   n, i;
    double h, x, f1, f2, f, send, sodd, seven, aold, anew, error;

    //  compute first approximation using a single subinterval

    h = x2 - x1;
    n = 1;
    x  = 0.5*(x1+x2);

    f1 = func(x1);
    f2 = func(x2);
    f  = func(x);

    send  = f1 + f2;
    sodd  = 0.0;
    seven = f;
    aold  = (send+4.0*seven)*h/6.0;

    //  halve interval length and double number of subintervals

    do
    {
        h = 0.5*h;
        n += n;
        if (n > n_simp)
            throw Exception(": Integral has not reached the required accuracy");

        //  compute new approximation to the value of the integral

        sodd += seven;
        seven = 0.0;
        x = x1 - 0.5*h;
        for (i = 1; i <= n; ++i)
        {
            x += h;
            f = func(x);
            seven += f;
        }
        anew = (2.0*(2.0*seven+sodd)+send)*h/6.0;

        //  test the fractional error

        error = fabs((anew-aold)/aold);
        if (error < eps_simp) break;

        aold = anew;
    } while (1);

    return anew;
}
//---------------------------------------------------------------------------
double function1(double x)
{
    double c, h1, h2, al1, al2, aln, f;

    //  set some geometrical parameters

    c   = cos(x-para.thp);
    h1  = sqrt(para.c1-para.d1*c);
    h2  = sqrt(para.c2-para.d2*c);
    al1 = para.e1 - para.fp*c;
    al2 = para.e2 - para.fp*c;

    // calculate the laogarithmic term aln for case al1 > -al/2 or al1 < -al/2

    aln = (al1 > -0.5*para.al) ? log((al2+h2)/(al1+h1)) : log((-al1+h1)/(-al2+h2));

    //  calculate the funtion

    f = (h2-h1)*para.sina + aln*(para.r1-al1*para.sina);

    return f;
}
//---------------------------------------------------------------------------
double function2(double x)
{
    double c, h1, h2, al1, al2, ss, aln, f;

    //  set some geometrical parameters

    c  = cos(x);
    h1 = sqrt(para.c1-para.d1*c);
    h2 = sqrt(para.c2-para.d2*c);
    al1 = para.e1 - para.fp*c;
    al2 = para.e2 - para.fp*c;
    ss  = para.sina*para.sina*sin(x)*sin(x);

    // calculate the laogarithmic term aln

    aln = log((-al1+h1)*(al2+h2)/(4.0*para.rp*para.rp*(1.0-ss)));

    //  calculate the funtion

    f = (h2-h1)*para.sina + aln*(para.r1-al1*para.sina);

    return f;
}
//---------------------------------------------------------------------------
void Solve_Full_Matrix_Equation(double p[], double v[], int lm)
{
    int   l, la, lb, lc, l1, l2, i, ia, i1, i2, m, ma, n, k;
    double pd, pm, vx;

    InputData[AI]->ListBox1->Items->Add
    ("Solving the matrix equation");
    InputData[AI]->ListBox1->Items->Add("");
    InputData[AI]->ListBox1->Update();

    //  set various constants

    l2 = lm * lm;
    l1 = lm - 1;

    //  guassian elimination

    ia = -lm;
    for (l = 1; l <= l1; ++l)
    {
        InputData[AI]->ListBox1->Items->Strings[InputData[AI]->ListBox1->Items->Count-1] = "Gaussian elimination - " + IntToStr(l);
        FCP_Form->ListBox1->Items->Strings[FCP_Form->ListBox1->Items->Count-1] = "Gaussian elimination - " + IntToStr(l);
        FCP_Form->ListBox1->Update();

        ia += lm;
        i1  = ia + l;
        i2  = ia + lm;
        pd  = p[i1];
        if (pd == 0.0)
            throw Exception(": The element on diagonal of matrix is zero");

        for (i = i1; i <= i2; ++i) p[i] = p[i]/pd;
        v[l] = v[l]/pd;
        la = l + 1;
        ma = (l-1)*lm;
        for (k = la; k <= lm; ++k)
        {
            ma += lm;
            pm  = p[ma+l];
            for (n = l; n <= lm; ++n)
            {
                m = ma + n;
                p[m] -= pm*p[ia+n];
            }
            v[k] -= pm*v[l];
        }
    }

    //  backward substitution

    InputData[AI]->ListBox1->Items->Add("");
    FCP_Form->ListBox1->Items->Add("");
    FCP_Form->ListBox1->Update();
    
    v[lm] = v[lm]/p[l2];
    la = lm;
    for (l = 1; l <= l1; ++l)
    {
        la--;
        InputData[AI]->ListBox1->Items->Strings[InputData[AI]->ListBox1->Items->Count-1] = "Backward substitution - " + IntToStr(la);
        FCP_Form->ListBox1->Items->Strings[FCP_Form->ListBox1->Items->Count-1] = "Backward substitution - " + IntToStr(la);
        FCP_Form->ListBox1->Update();

        lb = la*lm;
        lc = lb - l + 1;
        vx = v[la];
        i  = la;
        for (k = lc; k <=lb; ++k)
        {
            i++;
            vx -= p[k]*v[i];
        }

        //  store the solution in array v

        v[la] = vx;
    }
}
//---------------------------------------------------------------------------
void Compute_Capacitance(int num_subele, double *capp)
{
    int    l;
    double eng, vm, r1, dz, dr, dth, al, q;

    //  set various constants

    eng = 0.0;
    vm  = 0.0;

    //  loop for each electrode and calculate the electrostatic energy

    for (l = 1; l <= num_subele; ++l)
    {
        r1  = subele[l].zrt[2];
        dz  = subele[l].zrt[4] - subele[l].zrt[1];
        dr  = subele[l].zrt[5] - subele[l].zrt[2];
        dth = subele[l].zrt[6] - subele[l].zrt[3];
        al  = sqrt(dz*dz+dr*dr);
        q   = subele[l].sigma*(r1+0.5*dr)*al*dth;
        eng += fabs(q*subele[l].v);
        if (vm < fabs(subele[l].v)) vm = fabs(subele[l].v);
    }

    //  calculate the capacitance

    *capp = 1.e12*eng/(vm*vm);
    if(InputData[AI]->coor.symmetry == 1) *capp *= 2.0;
}
//---------------------------------------------------------------------------
void Compute_Axial_Ele_Def_Fields(int num_subele)
{
    int   i, l, nz1;
    double pi, dz0, zp, zpp, e0, d0, th1, th2, dz, dr, al, fm1, fm3, cg;

    //  set various constants

    pi = 4.0*atan(1.0);
    dz0 = InputData[AI]->coor.z_range/(double)InputData[AI]->coor.nj;
    nz1 = (InputData[AI]->coor.symmetry == 0) ? 2*InputData[AI]->coor.nj+1 : InputData[AI]->coor.nj+1;
    e0 = 8.854e-12;
    d0 = 1.0/(4.*pi*e0);

    InputData[AI]->AF[1].fn = new double[nz1+1];
    InputData[AI]->AF[2].fn = new double[nz1+1];

    //  initialise f1 and f3 to zero

    for (i = 1; i <= nz1; ++i)
        InputData[AI]->AF[1].fn[i] = InputData[AI]->AF[2].fn[i] = 0.0;

    //  loop for each subelectrode

    for (l = 1; l <= num_subele; ++l)
    {
        zp = (InputData[AI]->coor.symmetry == 1) ?
              InputData[AI]->coor.zc - InputData[AI]->coor.z_range - dz0 : -InputData[AI]->coor.z_range - dz0;

        //  set geometrical parameters

        cpar.x1 = subele[l].zrt[1];
        cpar.y1 = subele[l].zrt[2];
        th1     = subele[l].zrt[3];
        cpar.x2 = subele[l].zrt[4];
        cpar.y2 = subele[l].zrt[5];
        th2     = subele[l].zrt[6];
        dz      = cpar.x2 - cpar.x1;
        dr      = cpar.y2 - cpar.y1;
        al      = sqrt (dz*dz+dr*dr);
        cpar.al5   = 0.5*al;
        cpar.cos1  = dz/al;
        cpar.sin1  = dr/al;
        cpar.cos2  = cpar.cos1*cpar.cos1;
        cpar.sin2  = cpar.sin1*cpar.sin1;
        cpar.cos3  = cpar.cos1*cpar.cos2;
        cpar.sin3  = cpar.sin1*cpar.sin2;
        cpar.cos4  = cpar.cos2*cpar.cos2;
        cpar.sin4  = cpar.sin2*cpar.sin2;
        cpar.cos20 = cpar.cos2 - cpar.sin2;
        cpar.sin20 = 2.0*cpar.sin1*cpar.cos1;

        //  set two coefficients c1 and c3

        cpar.c1 = 4.0*d0*subele[l].sigma*(sin(th2)-sin(th1));
        cpar.c3 = 5.0*d0*subele[l].sigma*(sin(3.0*th2)-sin(3.0*th1))/6.0;

        //  loop for each point at z axis

        for (i = 1; i <= nz1; ++i)
        {
            zp += dz0;

            //  calculate deflection field functions f1 and f3

            Set_Axial_Ele_Def_Field_Functions(zp, i);

            if (InputData[AI]->coor.symmetry == 1)
            {
                zpp = InputData[AI]->coor.zc - zp;
                Set_Axial_Ele_Def_Field_Functions(zpp, i);
            }
        }
    }

    //  find out the maximum values of f1(z) and f3(z) and reset f3(z)

    fm1 = 0.0;
    fm3 = 0.0;
    for (i = 1; i <= nz1; ++i)
    {
        if (fm1 < fabs(InputData[AI]->AF[1].fn[i])) fm1 = fabs(InputData[AI]->AF[1].fn[i]);
        if (fm3 < fabs(InputData[AI]->AF[2].fn[i])) fm3 = fabs(InputData[AI]->AF[2].fn[i]);
    }
    cg = (fm3 < 1.0e-3*fm1) ? 0.0 : 1.0;

    for (i = 1; i <= nz1; ++i) InputData[AI]->AF[2].fn[i] *= cg;
}
//---------------------------------------------------------------------------
void Set_Axial_Ele_Def_Field_Functions(double zp, int i)
{
    double dz1, dz2, al1, al2, h1, h2, h11, h21, h12, h22, h13, h23,
           h14, h24, h15, h25, h16, h26, al12, al13, al15, al22, al23, al25,
           b, b2, b3,  eps, s1, s3;

    //  set various parameters

    dz1 = cpar.x1 - zp;
    dz2 = cpar.x2 - zp;
    al1 = dz1*cpar.cos1 + cpar.y1*cpar.sin1;
    al2 = dz2*cpar.cos1 + cpar.y2*cpar.sin1;
    h1  = sqrt (cpar.y1*cpar.y1+dz1*dz1);
    h2  = sqrt (cpar.y2*cpar.y2+dz2*dz2);

    h11 = 1.0/h1;
    h21 = 1.0/h2;
    h12 = h11*h11;
    h22 = h21*h21;
    h13 = h11*h12;
    h23 = h21*h22;
    h14 = h12*h12;
    h24 = h22*h22;
    h15 = h12*h13;
    h25 = h22*h23;
    h16 = h13*h13;
    h26 = h23*h23;

    if (fabs(al1) < 1.e-10)
    {
        al13 = 0.0;
        al15 = 0.0;
    }
    else
    {
        al12 = al1 * al1;
        al13 = al1 * al12;
        al15 = al12* al13;
    }

    if (fabs(al2) < 1.e-10)
    {
        al23 = 0.0;
        al25 = 0.0;
    }
    else
    {
        al22 = al2 * al2;
        al23 = al2 * al22;
        al25 = al22* al23;
    }

    b  = cpar.y1*cpar.cos1 - dz1*cpar.sin1;
    b2 = b * b;
    b3 = b * b2;

    //  calculate deflcetion field funcitons f1 and f3

    eps = 0.75*b2*(h12+h22);
    s1  = cpar.cos20*(al2*h21-al1*h11)-cpar.sin20*b*(h21-h11);
    s3  = -4.0*b*cpar.sin3*cpar.cos1*(h23-h13)/3.0
          -0.4*b3*cpar.sin20*cpar.cos20*(h25-h15);

    if (al1 < -cpar.al5)
        s1 += cpar.sin2*log((h1-al1)/(h2-al2));
    else
        s1 += cpar.sin2*log((h2+al2)/(h1+al1));

    if (eps < 1.e-4)
        s3 += 0.5*cpar.sin4*fabs(h22-h12)+1.5*cpar.sin2*cpar.cos2*b2*fabs(h24-h14)
             +cpar.cos4*b2*b2*fabs(h26-h16)/6.0;
    else
        s3 += (0.2*(cpar.sin4-6.0*cpar.sin2*cpar.cos2+cpar.cos4)*(al25*h25-al15*h15)
             +(6.0*cpar.sin2*cpar.cos2-2.0*cpar.cos4)*(al23*h23-al13*h13)/3.0
             +cpar.cos4*(al2*h21-al1*h11))/b2;

  InputData[AI]->AF[1].fn[i] -= cpar.c1*s1;
  InputData[AI]->AF[2].fn[i] -= cpar.c3*s3;
}

