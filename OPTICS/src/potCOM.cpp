//---------------------------------------------------------------------------
#include <vcl.h>
#include <stdio.h>
#pragma hdrstop

#include "AberMain.h"
#include "AberIO.h"
#include "AberGRA.h"
#include "ChildWin.h"
#include "FieldFEM.h"
#include "potCOM.h"
#include "GUIPlot.h"

#pragma package(smart_init)

double                  mesh_scale, mesh_scale_r, *eq_pot, *zp, *rp;

//---------------------------------------------------------------------------
void Read_Potential_At_Mesh_Nodes(double vp[], int H13, int nk)
{
    int    i, j, j1, j2, ij, k, n, SubNum1, SubNum2;
    char   buff[251];
    String line, InDataS[251], buff_str;

    if(nk == 1)
    {
        if(H13 == 3)
            while (fgets(buff, 250, InputData[AI]->pot_file) != NULL)
            {
                buff_str = buff;
                line = Trim(buff_str);
                if( line.Pos("Harmonic- 3" ) ) break;
            }
        else
            for(n=1; n <= 4; ++ n) fgets(buff, 250, InputData[AI]->pot_file);
    }

    while (fgets(buff, 250, InputData[AI]->pot_file) != NULL)
    {
        buff_str = buff;
        line = Trim(buff_str);
        if( line.Length() == 0 ) continue;

        if( line.Pos("Computed" ) ) break;

        SubNum1 = Set_Substrings(line, InDataS);

        InputData[AI]->ErrorLineHighlight = 0;
        if( !Check_Valid_Data (InDataS[1]) ) continue;

        j1 = InDataS[1].ToInt();
        j2 = InDataS[SubNum1].ToInt();

        fgets(buff, 250, InputData[AI]->pot_file);
        line = buff;
        SubNum2 = Set_Substrings(line, InDataS);

        if(SubNum2 == SubNum1+1)
            for(i=1; i <= InputData[AI]->mesh.i1; ++i)
            {
                k = 1;
                for(j=j1; j <= j2; ++j)
                {
                    ij = (j-1)*InputData[AI]->mesh.i1 + i;
                    vp[ij] = InDataS[++k].ToDouble();
                }

                fgets(buff, 250, InputData[AI]->pot_file);
                line = buff;
                Set_Substrings(line, InDataS);
            }
     }
}
//---------------------------------------------------------------------------
void Compute_Elens_Potential(int EleNum, double vele[])
{
    int k, kmax, n;
    double* vpot;

    rewind (InputData[AI]->pot_file);

    kmax = InputData[AI]->mesh.j1*InputData[AI]->mesh.i1;
    vpot = new double[kmax+1];

    for(k=1; k <= kmax; ++k) InputData[AI]->node[k].pot = 0.0;

    for(n=1; n <= EleNum; ++n)
    {
        Read_Potential_At_Mesh_Nodes(vpot, 0, n);

        for(k=1; k <= kmax; ++k) InputData[AI]->node[k].pot += vele[n]*vpot[k];
    }

    Find_Min_and_Max_Pot();

    delete[] vpot;
}
//---------------------------------------------------------------------------
void Compute_Mlens_Potential()
{
    int k, kmax;
    double* vpot;

    rewind (InputData[AI]->pot_file);

    kmax = InputData[AI]->mesh.j1*InputData[AI]->mesh.i1;
    vpot = new double[kmax+1];

    Read_Potential_At_Mesh_Nodes(vpot, 0, 1);

    for(k=1; k <= kmax; ++k) InputData[AI]->node[k].pot = vpot[k];

    Find_Min_and_Max_Pot();

    delete[] vpot;
}
//---------------------------------------------------------------------------
void Compute_Def_Potential(int DefNum, int H13)
{
    int k, kmax, n;
    double* vpot;

    rewind (InputData[AI]->pot_file);

    kmax = InputData[AI]->mesh.j1*InputData[AI]->mesh.i1;
    vpot = new double[kmax+1];

    for(k=1; k <= kmax; ++k) InputData[AI]->node[k].pot = 0.0;

    for(n=1; n <= DefNum; ++n)
    {
        Read_Potential_At_Mesh_Nodes(vpot, H13, n);

        for(k=1; k <= kmax; ++k) InputData[AI]->node[k].pot += vpot[k];
    }

    Find_Min_and_Max_Pot();

    delete[] vpot;
}
//---------------------------------------------------------------------------
void Find_Min_and_Max_Pot()
{
    int k, kmax;

    kmax = InputData[AI]->mesh.j1*InputData[AI]->mesh.i1;

    min_pot = max_pot = InputData[AI]->node[1].pot;

    for(k=1; k <= kmax; ++k)
    {
        if(InputData[AI]->node[k].pot < min_pot) min_pot = InputData[AI]->node[k].pot;
        if(InputData[AI]->node[k].pot > max_pot) max_pot = InputData[AI]->node[k].pot;
    }
}
//---------------------------------------------------------------------------
void Set_EP_Plot_Box(TImage* Image1, PlotBox box[], int FS)
{
    int width, height;
    double z_range, r_range;

    //  set box for plot

    width  = Image1->Width;
    height = Image1->Height;

    box[0].xl = 0.0;
    box[0].yt = 0.0;
    box[0].xr = (double)width;
    box[0].yb = (double)height;

    //  z and r ranges of mash and the max. of them

    z_range = InputData[AI]->node[InputData[AI]->mesh.j1*InputData[AI]->mesh.i1].z - InputData[AI]->node[1].z;
    r_range = 2.0*InputData[AI]->node[1].r;
    if(InputData[AI]->mesh.symmetry == 1) z_range *= 2.0;

    if(InputData[AI]->Zoom2_H == InputData[AI]->Zoom2_V)
    {
      if(z_range/r_range > (double)width/(double)height)
        mesh_gra.length = mesh_gra.length_y = 0.7*width;
      else
        mesh_gra.length = mesh_gra.length_y = 0.8*height;
    }
    else
    {
        if(InputData[AI]->Zoom2_H >InputData[AI]->Zoom2_V)
          mesh_gra.length   = 0.8*width;
        else
          mesh_gra.length_y = 0.8*height;
    }


    if(FS)
    {
      mesh_gra.aspect_ratio_FS = (double)width/(double)height;
    }
    else
    {
      mesh_gra.aspect_ratio =    (double)width/(double)height;
      mesh_gra.aspect_ratio_FS = (double)width/(double)height;
    }

    double factor = sqrt(mesh_gra.aspect_ratio_FS/mesh_gra.aspect_ratio);

    if(FS)
    {
       factor /= 1.01355;

       double new_width  = (double)(width)*factor;
       double new_height = (double)(height)/factor;

       double dx = (new_width  - (double)width)/2.0;
       double dy = (new_height - (double)height)/2.0;

       box[0].xl = -dx;
       box[0].yt = -dy;
       box[0].xr = (double)width  + dx;
       box[0].yb = (double)height + dy;

       GUIWind(box[0].xl, box[0].xr, box[0].yb, box[0].yt, FS);
    }

}
//---------------------------------------------------------------------------
void Set_EP_Graph(int width, int height)
{
    int    kmax, n;
    double z_range, r_range, z_centre, r_centre;

    kmax = InputData[AI]->mesh.j1*InputData[AI]->mesh.i1;

    //  z and r ranges of mash and the max. of them

    z_range = fabs(InputData[AI]->node[kmax].z - InputData[AI]->node[1].z);
    r_range = 2.0*fabs(InputData[AI]->node[1].r);
    if(InputData[AI]->mesh.symmetry == 1) z_range *= 2.0;

    if(InputData[AI]->Zoom2_H == InputData[AI]->Zoom2_V)
    {
      mesh_gra.zr_max = (z_range > r_range) ? z_range : r_range;

      //  set mesh scale

      mesh_scale = mesh_scale_r = mesh_gra.length /mesh_gra.zr_max;
    }
    else
    {
        mesh_gra.z_max = z_range;
        mesh_gra.r_max = r_range;

        if(InputData[AI]->Zoom2_H >InputData[AI]->Zoom2_V)
          mesh_scale   = mesh_gra.length /z_range;
        else
          mesh_scale_r = mesh_gra.length_y /r_range;
    }

    z_centre = InputData[AI]->node[1].z + 0.5*z_range;
    if(InputData[AI]->mesh.symmetry == 1) z_centre = 0.0;
    r_centre = 0.0;

    for(n=1; n <= kmax; ++n)
    {
        mesh_gra.z[n] = 0.5*(double)width +(InputData[AI]->node[n].z-z_centre)*mesh_scale;
        mesh_gra.r[n] = 0.5*(double)height-(InputData[AI]->node[n].r-r_centre)*mesh_scale_r;
    }
}
//---------------------------------------------------------------------------
void Plot_Component_Graph(TCanvas *pCanvas, int bound, int FS)
{
    int  n, n1, n2, n3, n4;

    GUIPen(pCanvas, clFuchsia, 1, FS);

    //  plot graph frame

    n1 = InputData[AI]->mesh.i1;
    n2 = InputData[AI]->mesh.i1*InputData[AI]->mesh.j1;
    n3 = (InputData[AI]->mesh.j1-1)*InputData[AI]->mesh.i1+1;
    n4 = 1;

    GUIPen(pCanvas, clBlack, 1, FS);

    if(bound)
    {
        GUIMove(pCanvas, mesh_gra.z[n1], mesh_gra.r[n1], FS);
        GUIDraw(pCanvas, mesh_gra.z[n2], mesh_gra.r[n2], FS);
        GUIDraw(pCanvas, mesh_gra.z[n3], mesh_gra.r[n3], FS);
        GUIDraw(pCanvas, mesh_gra.z[n4], mesh_gra.r[n4], FS);
        GUIDraw(pCanvas, mesh_gra.z[n1], mesh_gra.r[n1], FS);
    }

    //  plot components

    if(InputData[AI]->mesh.inc == "Lens Electrode")
    {
        for(n=1; n <= InputData[AI]->mesh.n_el; ++n)
                Plot_Component(pCanvas,
                               InputData[AI]->lens_el[n].ia,
                               InputData[AI]->lens_el[n].ib,
                               InputData[AI]->lens_el[n].ja,
                               InputData[AI]->lens_el[n].jb, clBlack, FS);

        for(n=1; n <= InputData[AI]->mesh.n_diel; ++n)
                Plot_Component(pCanvas,
                               InputData[AI]->lens_diel[n].ia,
                               InputData[AI]->lens_diel[n].ib,
                               InputData[AI]->lens_diel[n].ja,
                               InputData[AI]->lens_diel[n].jb, clRed, FS);
    }

    else if(InputData[AI]->mesh.inc == "Lens Coil")
        for(n=1; n <= InputData[AI]->mesh.n_coil; ++n)
                Plot_Component(pCanvas,
                               InputData[AI]->lens_coil[n].ia,
                               InputData[AI]->lens_coil[n].ib,
                               InputData[AI]->lens_coil[n].ja,
                               InputData[AI]->lens_coil[n].jb, clRed, FS);

    else if(InputData[AI]->mesh.inc == "Lens Polepiece")
        for(n=1; n <= InputData[AI]->mesh.n_pl; ++n)
                Plot_Component(pCanvas,
                               InputData[AI]->lens_pl[n].ia,
                               InputData[AI]->lens_pl[n].ib,
                               InputData[AI]->lens_pl[n].ja,
                               InputData[AI]->lens_pl[n].jb, clBlack, FS);

    else if(InputData[AI]->mesh.inc == "Lens Circuit" || InputData[AI]->mesh.inc == "Lens Saturation")
    {
        for(n=1; n <= InputData[AI]->mesh.n_pl; ++n)
                Plot_Component(pCanvas,
                               InputData[AI]->lens_pl[n].ia,
                               InputData[AI]->lens_pl[n].ib,
                               InputData[AI]->lens_pl[n].ja,
                               InputData[AI]->lens_pl[n].jb, clBlack, FS);

        for(n=1; n <= InputData[AI]->mesh.n_coil; ++n)
                Plot_Component(pCanvas,
                               InputData[AI]->lens_coil[n].ia,
                               InputData[AI]->lens_coil[n].ib,
                               InputData[AI]->lens_coil[n].ja,
                               InputData[AI]->lens_coil[n].jb, clRed, FS);
    }

    else if(InputData[AI]->mesh.inc == "Def Coil")
        for(n=1; n <= InputData[AI]->mesh.n_coil; ++n)
                Plot_Component(pCanvas,
                               InputData[AI]->defl_coil[n].ia,
                               InputData[AI]->defl_coil[n].ib,
                               InputData[AI]->defl_coil[n].ja,
                               InputData[AI]->defl_coil[n].jb, clRed, FS);

    else if(InputData[AI]->mesh.inc == "Def Coil-Fe")
    {
        for(n=1; n <= InputData[AI]->mesh.n_pl; ++n)
                Plot_Component(pCanvas,
                               InputData[AI]->defl_fe[n].ia,
                               InputData[AI]->defl_fe[n].ib,
                               InputData[AI]->defl_fe[n].ja,
                               InputData[AI]->defl_fe[n].jb, clBlack, FS);

        for(n=1; n <= InputData[AI]->mesh.n_coil; ++n)
                Plot_Component(pCanvas,
                               InputData[AI]->defl_coil[n].ia,
                               InputData[AI]->defl_coil[n].ib,
                               InputData[AI]->defl_coil[n].ja,
                               InputData[AI]->defl_coil[n].jb, clRed, FS);
    }

    else if(InputData[AI]->mesh.inc == "Def Electrode")
        for(n=1; n <= InputData[AI]->mesh.n_el; ++n)
                Plot_Component(pCanvas,
                               InputData[AI]->defl_el[n].ia,
                               InputData[AI]->defl_el[n].ib,
                               InputData[AI]->defl_el[n].ja,
                               InputData[AI]->defl_el[n].jb, clBlack, FS);
}
//---------------------------------------------------------------------------
void Set_EP_Lines_Parameters (int *num_lines)
{
    int    n, nl, nv, m;
    double vini, vfin, dv, veqp;

    //  set the number of equi-potential lines

    nl = 0;
    for(n=1; n <= InputData[AI]->mesh.n_section; ++n)
    {
        vini = InputData[AI]->mesh.pot_ini[n];
        vfin = InputData[AI]->mesh.pot_fin[n];
        dv   = InputData[AI]->mesh.pot_step[n];

        if(vini == vfin || dv == 0)
        {
            if(vini >= min_pot && vini <= max_pot) ++nl;
        }
        else
        {
            nv = (int)( (vfin-vini)/dv + 0.5 ) + 1;
            for (m = 1; m <= nv; ++m)
            {
                veqp = vini + (double)(m-1)*dv;
                if (veqp >= min_pot && veqp <= max_pot)
                ++nl;
            }
        }
    }

    *num_lines = nl;

    //  set the potential of each equi-potential line

    eq_pot = new double[nl+1];

    nl = 0;
    for(n=1; n <= InputData[AI]->mesh.n_section; ++n)
    {
        vini = InputData[AI]->mesh.pot_ini[n];
        vfin = InputData[AI]->mesh.pot_fin[n];
        dv   = InputData[AI]->mesh.pot_step[n];

        if(vini == vfin || dv == 0)
        {
            if(vini >= min_pot && vini <= max_pot)
                eq_pot[++nl] = vini;

        }
        else
        {
            nv = (int)( (vfin-vini)/dv + 0.5 ) + 1;
            for (m = 1; m <= nv; ++m)
            {
                veqp = vini + (double)(m-1)*dv;
                if (veqp >= min_pot && veqp <= max_pot)
                    eq_pot[++nl] = veqp;
            }
        }
    }
}
//---------------------------------------------------------------------------
void Plot_EquiPotential_lines
     (TCanvas *pCanvas, int num_lines, int width, int height, int FS)
{
    int n;

    GUIPen(pCanvas, clGreen, 1, FS);

    zp = new double[4*(InputData[AI]->mesh.i1+InputData[AI]->mesh.j1)+1];
    rp = new double[4*(InputData[AI]->mesh.i1+InputData[AI]->mesh.j1)+1];

    //  do loop for each equi-potential line

    for(n=1; n <= num_lines; ++n)
        Plot_Each_EP_Line(pCanvas, width, height, n, FS);

    delete[] zp;
    delete[] rp;
}
//---------------------------------------------------------------------------
void Plot_Each_EP_Line(TCanvas *pCanvas, int width, int height, int n, int FS)
{
    int    i, j, k, kmax, m;
    int    lflag, istart, jstart = 0;
    double alpha, z_range, z_centre, r_centre;
    double *epl_z, *epl_r;

    kmax = InputData[AI]->mesh.i1*InputData[AI]->mesh.j1;

    //  set d[] = pot[] - eq_pot[]
    //  if fabs(d[] < 1e-20, set d[] = 1e-20

    for (k=1; k <= kmax; ++k)
    {
        InputData[AI]->node[k].d = InputData[AI]->node[k].pot - eq_pot[n];
        if (fabs(InputData[AI]->node[k].d) < 1.e-20) InputData[AI]->node[k].d = 1.e-20;
    }


    //  set flag arrays dz[] and dr[]

    for (j = 1; j <  InputData[AI]->mesh.j1; ++j)
    for (i = 1; i <= InputData[AI]->mesh.i1; ++i)
    {
        k = (j-1)*InputData[AI]->mesh.i1 + i;
        if (InputData[AI]->node[k].d*InputData[AI]->node[k+InputData[AI]->mesh.i1].d < 0.0) InputData[AI]->node[k].dz = 1;
        else InputData[AI]->node[k].dz = 0;
    }

    for (j = 1; j <= InputData[AI]->mesh.j1; ++j)
    for (i = 1; i <  InputData[AI]->mesh.i1; ++i)
    {
      k = (j-1)*InputData[AI]->mesh.i1 + i;
      if (InputData[AI]->node[k].d*InputData[AI]->node[k+1].d < 0.0) InputData[AI]->node[k].dr = 1;
      else InputData[AI]->node[k].dr = 0;
    }

    //  set m = 0 for start of equipotential

    m = 0;

    //  test for start of equipotential on left-hand z-boundary

    lflag = 1;
    istart = 0;
    left:
    do
    {
        ++istart;
        i = istart;
        j = 0;
        if (InputData[AI]->node[j*InputData[AI]->mesh.i1+i].dr) goto eright;
    } while (istart < InputData[AI]->mesh.i1-1);

    //  test for start of equipotential on upper r-boundary

    lflag = 2;
    jstart = 0;
    upper:
    do
    {
        ++jstart;
        i = 0;
        j = jstart;
        if (InputData[AI]->node[(j-1)*InputData[AI]->mesh.i1+i+1].dz) goto elower;
      } while ( jstart < InputData[AI]->mesh.j1-1);

    //  test for start of equipotential on right_hand z-boundary

    lflag = 3;
    istart = 0;
    right:
    do
    {
        ++istart;
        i = istart;
        j = InputData[AI]->mesh.j1;
        if (InputData[AI]->node[(j-1)*InputData[AI]->mesh.i1+i].dr) goto eleft;
    } while (istart < InputData[AI]->mesh.i1-1);

    //  test for start of equipotential on lower r-boundary

    lflag  = 4;
    jstart = 0;
    lower:
    do
    {
        ++jstart;
        i = InputData[AI]->mesh.i1;
        j = jstart;
        if (InputData[AI]->node[(j-1)*InputData[AI]->mesh.i1+i].dz) goto eupper;
    } while (jstart < InputData[AI]->mesh.j1-1);

    //  test for start of equipotential on interior radial mesh line

    lflag = 5;
    jstart = 1;
    interior:
    do
    {
        ++jstart;
        istart = 0;
        do
        {
            ++istart;
            i = istart;
            j = jstart;
            if (InputData[AI]->node[(j-1)*InputData[AI]->mesh.i1+i].dr) goto eleft;
        } while (istart < InputData[AI]->mesh.i1-1);
    } while (jstart < InputData[AI]->mesh.j1-1);

    //  test for start of equipotential on interior axial mesh line
    //  is unnecessary, since such line will have been plotted

    //  do next equipotential

    goto eloop;

    //  exit from cuurent quadrilateral at right-hand edge

    eright:
    ++j;
    k     = (j-1)*InputData[AI]->mesh.i1 + i;
    alpha = InputData[AI]->node[k].d/(InputData[AI]->node[k].d-InputData[AI]->node[k+1].d);

    ++m;
    zp[m] = InputData[AI]->node[k].z - alpha*(InputData[AI]->node[k].z-InputData[AI]->node[k+1].z);
    rp[m] = InputData[AI]->node[k].r - alpha*(InputData[AI]->node[k].r-InputData[AI]->node[k+1].r);

    InputData[AI]->node[k].dr = 0;
    if (j == InputData[AI]->mesh.j1) goto plote;
    goto ecurrent;

    //  exit from current quadrilateral at lower edge

    elower:
    ++i;
    k     = (j-1)*InputData[AI]->mesh.i1 + i;
    alpha = InputData[AI]->node[k].d/(InputData[AI]->node[k].d-InputData[AI]->node[k+InputData[AI]->mesh.i1].d);

    ++m;
    zp[m] = InputData[AI]->node[k].z - alpha*(InputData[AI]->node[k].z-InputData[AI]->node[k+InputData[AI]->mesh.i1].z);
    rp[m] = InputData[AI]->node[k].r - alpha*(InputData[AI]->node[k].r-InputData[AI]->node[k+InputData[AI]->mesh.i1].r);

    InputData[AI]->node[k].dz = 0;
    if (i == InputData[AI]->mesh.i1) goto plote;
    goto ecurrent;

    //  exit from current quadrilateral at left-hand edge

    eleft:
    k     = (j-1)*InputData[AI]->mesh.i1 + i;
    alpha = InputData[AI]->node[k].d/(InputData[AI]->node[k].d-InputData[AI]->node[k+1].d);

    ++m;
    zp[m] = InputData[AI]->node[k].z - alpha*(InputData[AI]->node[k].z-InputData[AI]->node[k+1].z);
    rp[m] = InputData[AI]->node[k].r - alpha*(InputData[AI]->node[k].r-InputData[AI]->node[k+1].r);

    InputData[AI]->node[k].dr = 0;
    if (j == 1) goto plote;
    --j;
    goto ecurrent;

    //  exit from current quadrilateral at upper edge

    eupper:
    k     = (j-1)*InputData[AI]->mesh.i1 + i;
    alpha = InputData[AI]->node[k].d/(InputData[AI]->node[k].d-InputData[AI]->node[k+InputData[AI]->mesh.i1].d);

    ++m;
    zp[m] = InputData[AI]->node[k].z - alpha*(InputData[AI]->node[k].z-InputData[AI]->node[k+InputData[AI]->mesh.i1].z);
    rp[m] = InputData[AI]->node[k].r - alpha*(InputData[AI]->node[k].r-InputData[AI]->node[k+InputData[AI]->mesh.i1].r);

    InputData[AI]->node[k].dz = 0;
    if (i == 1) goto plote;
    --i;

    //  determine side of exit from current quadrilateral

    ecurrent:
    k     = (j-1)*InputData[AI]->mesh.i1 + i;
    if (InputData[AI]->node[k+InputData[AI]->mesh.i1].dr) goto eright;
    if (InputData[AI]->node[k+1].dz)       goto elower;
    if (InputData[AI]->node[k].dr)         goto eleft;
    if (InputData[AI]->node[k].dz)         goto eupper;

    //  end of an interior equipotential forming a closed loop

    //  set final coordinates of loop equal to initial coordinates

    ++m;
    zp[m] = zp[1];
    rp[m] = rp[1];

    //  plot equipotential

    plote:

    epl_z = new double[m+1];
    epl_r = new double[m+1];

    z_range = fabs(InputData[AI]->node[kmax].z - InputData[AI]->node[1].z);
    if(InputData[AI]->mesh.symmetry == 1) z_range *= 2.0;

    z_centre = InputData[AI]->node[1].z + 0.5*z_range;
    if(InputData[AI]->mesh.symmetry == 1) z_centre = 0.0;
    r_centre = 0.0;

    for(i=1; i <= m; ++i)
    {
        epl_z[i] = 0.5*(double)width +(zp[i]-z_centre)*mesh_scale;
        epl_r[i] = 0.5*(double)height-(rp[i]-r_centre)*mesh_scale_r;
    }

    Plot_Grid_Line(pCanvas, epl_z, epl_r, 1, m, 1, FS);

    for (i = 1; i <= m; ++i)
    {
        rp[i] *= -1.0;;
        epl_z[i] = 0.5*(double)width +(zp[i]-z_centre)*mesh_scale;
        epl_r[i] = 0.5*(double)height-(rp[i]-r_centre)*mesh_scale_r;
    }
    Plot_Grid_Line(pCanvas, epl_z, epl_r, 1, m, 1, FS);

    delete[] epl_z;
    delete[] epl_r;

    //  set m = 0 and continue testing for start of an equipotential

    m = 0;
    if (lflag == 1) goto left;
    if (lflag == 2) goto upper;
    if (lflag == 3) goto right;
    if (lflag == 4) goto lower;
    if (lflag == 5) goto interior;

    //  end of loop

    eloop:  k = 1;
}

