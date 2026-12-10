//---------------------------------------------------------------------------
#include <vcl.h>
#include <stdio.h>
#include <math.h>
#pragma hdrstop
#pragma package(smart_init)

#include "AberMain.h"
#include "ChildWin.h"
#include "AberIO.h"
#include "AberCOM.h"
//#include "AberIcs.h"
#include "AberGRA.h"
//#include "AberPlot.h"
#include "EleLens.h"
#include "MagLens.h"
#include "Deflector.h"
#include "FieldFEM.h"
#include "FieldBIO.h"
#include "FieldCDM.h"
#include "potCOM.h"
#include "plot.h"
#include "GUIPlot.h"

//---------------------------------------------------------------------------
void  Set_Plot_Box(TImage* Image1, PlotBox box[], int ID, int FS)
{
    int Width, Height;
    double x0, y0, box_w, box_h;
    enum BoxID {EL_Field = 1, ML_Field, MD_Field, SD_Field, TD_Field,
                Focus_Ray, MD_Ray, SD_Ray, TD_Ray, AB_Spot, CD_Contour, Column_Plot};

    //  set box for plot

    Width  = Image1->Width;
    Height = Image1->Height;

    box[0].xl = 0.0;
    box[0].yt = 0.0;
    box[0].xr = (double)Width;
    box[0].yb = (double)Height;

    x0 = 100.0;
    y0 = 20.0;

    if(ID == EL_Field)
    {
        box_w = (double)Width -4.0-2.0*x0;
        box_h = ((double)Height-4.0-4.0*y0)/3.0;

        box[1].xl = x0;
        box[1].yt = y0;
        box[1].xr = x0 + box_w;
        box[1].yb = y0 + box_h;

        box[2].xl = x0;
        box[2].yt = box[1].yb+y0;
        box[2].xr = x0 + box_w;
        box[2].yb = box[2].yt + box_h;

        box[3].xl = x0;
        box[3].yt = box[2].yb + y0;
        box[3].xr = x0 + box_w;
        box[3].yb = box[3].yt + box_h;
    }
    else if(ID <= Focus_Ray && ID != ML_Field)
    {
        box_w = (double)Width -4.0-2.0*x0;
        box_h = ((double)Height-4.0-5.0*y0)/4.0;

        box[1].xl = x0;
        box[1].yt = y0;
        box[1].xr = x0 + box_w;
        box[1].yb = y0 + box_h;

        box[2].xl = x0;
        box[2].yt = box[1].yb+y0;
        box[2].xr = x0 + box_w;
        box[2].yb = box[2].yt + box_h;

        box[3].xl = x0;
        box[3].yt = box[2].yb + y0;
        box[3].xr = x0 + box_w;
        box[3].yb = box[3].yt + box_h;

        box[4].xl = x0;
        box[4].yt = box[3].yb+y0;
        box[4].xr = x0 + box_w;
        box[4].yb = box[4].yt + box_h;
    }
    else if(ID == ML_Field || (ID >= MD_Ray && ID <= TD_Ray))
    {
        box_w = (double)Width -4.0-2.0*x0;
        box_h = ((double)Height-4.0-3.0*y0)/2.0;

        box[1].xl = x0;
        box[1].yt = y0;
        box[1].xr = x0 + box_w;
        box[1].yb = y0 + box_h;

        box[2].xl = x0;
        box[2].yt = box[1].yb + y0;
        box[2].xr = x0 + box_w;
        box[2].yb = box[2].yt + box_h;
    }
    else if(ID == CD_Contour)
    {
        x0 = 0.3*((double)Width - 0.7*(double)Height);
        y0 = 0.15*(double)Height;

        box_h = 0.35*(double)Height;
        box_w = box_h;

        box[1].xl = x0;
        box[1].yt = y0;
        box[1].xr = x0 + box_w;
        box[1].yb = y0 + box_h;

        box[2].xl = box[1].xl;
        box[2].yt = box[1].yb;
        box[2].xr = box[2].xl + box_w;
        box[2].yb = box[2].yt + box_h;

        box[3].xl = box[2].xr;
        box[3].yt = box[2].yt;
        box[3].xr = box[3].xl + box_w;
        box[3].yb = box[3].yt + box_h;
    }
    else if(ID == Column_Plot)
    {
        y0 = 40.0;
        box_w = (double)Width -2.0*x0;
        box_h = (double)Height-2.0*y0;

        box[1].xl = x0;
        box[1].yt = y0;
        box[1].xr = x0 + box_w;
        box[1].yb = y0 + box_h;
    }

    if(FS)
    {
      mesh_gra.aspect_ratio_FS = (double)Width/(double)Height;
    }
    else
    {
      mesh_gra.aspect_ratio =    (double)Width/(double)Height;
      mesh_gra.aspect_ratio_FS = (double)Width/(double)Height;
    }

    double factor = sqrt(mesh_gra.aspect_ratio_FS/mesh_gra.aspect_ratio);

    if(FS)
    {
       factor /= 1.01355;

       double new_width  = (double)(Width)*factor;
       double new_height = (double)(Height)/factor;

       double dx = (new_width  - (double)Width)/2.0;
       double dy = (new_height - (double)Height)/2.0;

       if(ID == CD_Contour || ID == AB_Spot)
       {

         box[0].xl = -dx;
         box[0].yt = -dy;
         box[0].xr = (double)Width  + dx;
         box[0].yb = (double)Height + dy;
       }

       GUIWind(box[0].xl, box[0].xr, box[0].yb, box[0].yt, FS);
    }


}
//---------------------------------------------------------------------------
void  Draw_Plot_Box (TCanvas *pCanvas, const PlotBox& box, int ID, int FS)
{
    int     i;
    double  xLength, yLength, dx, dy;

    //  set pen's color to black and width to 1

    GUIPen(pCanvas, clBlack, 1, FS);

    //  draw box for plot

    GUIMove(pCanvas, box.xl, box.yb, FS);
    GUIDraw(pCanvas, box.xr, box.yb, FS);
    GUIDraw(pCanvas, box.xr, box.yt, FS);
    GUIDraw(pCanvas, box.xl, box.yt, FS);
    GUIDraw(pCanvas, box.xl, box.yb, FS);


    //  draw x and y intervals

    if(ID > 0)
    {
        //  draw x and y scales

        xLength = box.xr-box.xl;
        dx = 0.1*xLength;
        yLength = box.yb-box.yt;
        dy = 0.1*yLength;


        for(i=1; i <= 9; ++i)
        {
          GUIMove(pCanvas,box.xl+i*dx,   box.yb,        FS);
          GUIDraw(pCanvas,box.xl+i*dx,   box.yb-0.1*dx, FS);
          GUIMove(pCanvas,box.xl+i*dx,   box.yt,        FS);
          GUIDraw(pCanvas,box.xl+i*dx,   box.yt+0.1*dx, FS);

          GUIMove(pCanvas,box.xl,        box.yb-i*dy,   FS);
          GUIDraw(pCanvas,box.xl+0.1*dx, box.yb-i*dy,   FS);
          GUIMove(pCanvas,box.xr,        box.yb-i*dy,   FS);
          GUIDraw(pCanvas,box.xr-0.1*dx, box.yb-i*dy,   FS);
        }
    }
}
//---------------------------------------------------------------------------
void  Plot_Field_Function
    (TCanvas *pCanvas, const PlotBox& box, double f[], int nf, int ID, int FS)
{
    int    j;
    double xscale, yscale, z, fz, f_min, f_max;
    double zo, z1, f_zo, f_z1, f_znj, zi, f_zi;

    f_min = f_max = f[1];
    for(j=2; j <=  InputData[AI]->column.nj; ++j)
    {
        if(f[j] > f_max) f_max = f[j];
        if(f[j] < f_min) f_min = f[j];
    }

    if(f_min == 0.0 && f_max == 0.0)
    {
        f_min = -1.0;
        f_max =  1.0;
    }
    else if(f_min < 0.0 && f_max < 0.0)
        f_max = 0.0;
    else if(f_min > 0.0 && f_max > 0.0)
        f_min = 0.0;

    //  set x and y scales

    xscale = (box.xr-box.xl)/( InputData[AI]->focus.zia -  InputData[AI]->focus.zoa);
    yscale = (box.yb-box.yt)/(f_max-f_min);

    //  draw zero line

    if(f_min*f_max < 0.0)
    {
        GUIMove(pCanvas, box.xl, box.yt + f_max*yscale, FS);
        GUIDraw(pCanvas, box.xr, box.yt + f_max*yscale, FS);
    }

    //  set pen's color to red and width to 2

    GUIPen(pCanvas, clRed, 2, FS);


    //  draw line from object plane to the starting point:

    z1   = box.xl+(InputData[AI]->rays.z[1]-InputData[AI]->focus.zoa)*xscale;
    f_z1 = box.yt+(f_max-f[1])*yscale;
    zo   = box.xl;
    f_zo = (ID == 1 && nf == 1) ? f_z1 : box.yt+(f_max-0.0)*yscale;

    if(InputData[AI]->zoi.za-InputData[AI]->focus.zoa > 1.0e-4*InputData[AI]->rays.h_min)
    {
        GUIMove(pCanvas, zo, f_zo, FS);
        GUIDraw(pCanvas, z1, f_z1, FS);
    }
    else
        GUIMove(pCanvas, z1, f_z1, FS);

    //  plot the function f(z)

    for(j=1; j <=  InputData[AI]->column.nj; ++j)
    {
        z  = box.xl + ( InputData[AI]->rays.z[j]- InputData[AI]->focus.zoa)*xscale;
        fz = box.yt + (f_max-f[j])*yscale;

        GUIDraw(pCanvas, z, fz, FS);
    }


    //  draw line from the starting point to image plane:

    f_znj = box.yt+(f_max-f[InputData[AI]->column.nj])*yscale;
    zi    = box.xl + ( InputData[AI]->focus.zia- InputData[AI]->focus.zoa)*xscale;
    f_zi  = (ID == 1 && nf == 1) ? f_znj : box.yt+(f_max-0.0)*yscale;
    if( InputData[AI]->focus.zia-InputData[AI]->zoi.zb > 1.e-4*InputData[AI]->rays.h_min )
        GUIDraw(pCanvas, zi, f_zi, FS);

    Write_Field_Text (pCanvas, box, f_min, f_max, nf, ID, FS);
}
//---------------------------------------------------------------------------
void Write_Field_Text
    (TCanvas *pCanvas, const PlotBox &box, double r_min, double r_max,
    int nf, int ID, int FS)
{
    char c_min[30], c_max[30];
    int  xt, yt, xc_min, xc_max, yc_min, yc_max;

    //  write z min and max

    sprintf(c_min, "%8.2lf", InputData[AI]->focus.zoa*1.e3);
    sprintf(c_max, "%8.2lf", InputData[AI]->focus.zia*1.e3);

    xt     = (int)( 0.5*(box.xl+box.xr) );
    yt     = box.yb+2;
    xc_min = box.xl-30;
    xc_max = box.xr-30;

    GUIFont(pCanvas, clBlack, 8, "Courier New", FS);

    GUIWrite(pCanvas, xc_min, yt, c_min,   FS);
    GUIWrite(pCanvas, xc_max, yt, c_max,   FS);
    GUIWrite(pCanvas, xt,     yt, "z(mm)", FS);

    //  write f min and max

    sprintf(c_min, "%8.2e", r_min);
    sprintf(c_max, "%8.2e", r_max);

    xt     = box.xl - 65;
    yt     = (int)( 0.5*(box.yb+box.yt) ) - 4;
    yc_min = box.yb-8;
    yc_max = box.yt-4;

    GUIWrite(pCanvas, xt, yc_max, c_max, FS);
    GUIWrite(pCanvas, xt, yc_min, c_min, FS);

    GUIFont(pCanvas, clRed, 8, "Courier New", FS);

    if(ID == 1)
    {
        if(nf == 1)         GUIWrite(pCanvas, xt, yt, "V(z)",     FS);
        else if(nf == 2)    GUIWrite(pCanvas, xt, yt, "V'(z)",    FS);
        else if(nf == 3)    GUIWrite(pCanvas, xt, yt, "V\"(z)",   FS);
        else if(nf == 4)    GUIWrite(pCanvas, xt, yt, "V\"'(z)",  FS);
        else if(nf == 5)    GUIWrite(pCanvas, xt, yt, "V\"\"(z)", FS);
    }
    else if(ID == 2)
    {
        if(nf == 1)         GUIWrite(pCanvas, xt, yt, "B(z)",    FS);
        else if(nf == 2)    GUIWrite(pCanvas, xt, yt, "B'(z)",   FS);
        else if(nf == 3)    GUIWrite(pCanvas, xt, yt, "B\"(z)",  FS);
        else if(nf == 4)    GUIWrite(pCanvas, xt, yt, "B\"'(z)", FS);
    }
    else if(ID == 3)
    {
        if(nf == 1)         GUIWrite(pCanvas, xt, yt, "D1_x(z)", FS);
        else if(nf == 2)    GUIWrite(pCanvas, xt, yt, "D1_y(z)", FS);
        else if(nf == 3)    GUIWrite(pCanvas, xt, yt, "D3_x(z)", FS);
        else if(nf == 4)    GUIWrite(pCanvas, xt, yt, "D3_y(z)", FS);
    }
    else if(ID == 4)
    {
        if(nf == 1)         GUIWrite(pCanvas, xt, yt, "F1_x(z)", FS);
        else if(nf == 2)    GUIWrite(pCanvas, xt, yt, "F1_y(z)", FS);
        else if(nf == 3)    GUIWrite(pCanvas, xt, yt, "F3_x(z)", FS);
        else if(nf == 4)    GUIWrite(pCanvas, xt, yt, "F3_y(z)", FS);
    }
    else if(ID == 5)
    {
        if(nf == 1)         GUIWrite(pCanvas, xt, yt, "H1_x(z)", FS);
        else if(nf == 2)    GUIWrite(pCanvas, xt, yt, "H1_y(z)", FS);
        else if(nf == 3)    GUIWrite(pCanvas, xt, yt, "H3_x(z)", FS);
        else if(nf == 4)    GUIWrite(pCanvas, xt, yt, "H3_y(z)", FS);
    }
}
//---------------------------------------------------------------------------
void Set_Same_Scale_For_Ray_Pencils(double xa[], double xb[], int n, double *p_max)

{
  int i;

  double xa_max = 0.0;
  double xb_max = 0.0;

  double fract = 0.5;
  double factor;

  double* xbp = new double[n+1];
  double* xbc = new double[n+1];
  double* xbm = new double[n+1];


  for (i=0; i<=n; ++i)
  {
    if (fabs(xa[i]) > xa_max)  xa_max = fabs(xa[i]);
    if (fabs(xb[i]) > xb_max)  xb_max = fabs(xb[i]);
  }

  if(xa_max == 0.0) return;

  factor = fract * xb_max / xa_max;


  for (i=0; i<=n; ++i)
  {
    xbp[i] = xb[i] + factor*xa[i];
    xbc[i] = xb[i];
    xbm[i] = xb[i] - factor*xa[i];
  }


  for (i=0; i<=n; ++i)
  {
    if (fabs(xbp[i]) > *p_max)  *p_max = fabs(xbp[i]);
    if (fabs(xbm[i]) > *p_max)  *p_max = fabs(xbm[i]);
  }

  delete[] xbp;
  delete[] xbc;
  delete[] xbm;
}
//---------------------------------------------------------------------------
void  Plot_Pencil_Rays
    (TCanvas *pCanvas, const PlotBox& box, double z[], double* r[10], double p_max, int FD, int ID, int FS)
{
    int i, j;
    double r_range, r0, zp, rp, xscale, yscale;

    r_range = 1.1*p_max;

    //  set x and y scales

    xscale = (box.xr-box.xl)/( InputData[AI]->focus.zia -  InputData[AI]->focus.zoa);
    yscale = (box.yb-box.yt)/(2.0*r_range);

    Draw_Inter_Image_And_Aperture_Plane(pCanvas, box, r_range, xscale, yscale, "ray", FS);

    //  set pen's colors for pencil rays and pen's width to 2

    GUIPen(pCanvas, clBlue,   2, FS);

    //  move pen to the starting point:
    // (box_xl, box.yt + (r_range-r0)*yscale))

    for(i=1; i <= 9; ++i)
    {
        r0 = r[i][0];

        GUIMove(pCanvas, box.xl, box.yt + (r_range-r0)*yscale, FS);

        for(j=0; j <=  InputData[AI]->column.nj+1; ++j)
        {
                zp = box.xl + (z[j]- InputData[AI]->focus.zoa)*xscale;
                rp = box.yt + (r_range-r[i][j])*yscale;

                GUIDraw(pCanvas, zp, rp, FS);
        }
    }

    Write_Ray_Text (pCanvas, box, -r_range, r_range, FD, ID, FS);
}
//---------------------------------------------------------------------------
void  Plot_Rays
    (TCanvas *pCanvas, const PlotBox& box, double r[], int FD, int ID, int FS)
{
    int    j;
    double r_min, r_max, r_range, r_zi, r0,
           xscale, yscale, z, rz, zi, rp_zi;

    //  find max and min of r[]

    r_min = r_max = r[1];
    for(j=2; j <=  InputData[AI]->column.nj; ++j)
    {
        if(r[j] > r_max) r_max = r[j];
        if(r[j] < r_min) r_min = r[j];
    }

    if(r_min == 0.0 && r_max == 0.0)
    {
        r_min = -1.0;
        r_max =  1.0;
    }

    //  set plot range of ray = (-r_range, r_range)

    r_range = (fabs(r_max) > fabs(r_min)) ? fabs(r_max) : fabs(r_min);

    //  set ray value at final,image plane

// JR 24/3/05
// NOTE: r_zi is not set for MD ray (FD=7) - BUG

    r_zi = r_max;   // set default value

//  HL 7/3/05
//    r_zi =  r[ InputData[AI]->column.nj]
//          + r[2* InputData[AI]->column.nj] * ( InputData[AI]->focus.zia- InputData[AI]->zoi.zb);
    if(FD == 6)
    {
      if(ID == 1)
        r_zi =  InputData[AI]->rays.ra [InputData[AI]->column.nj]
               +InputData[AI]->rays.ra1[InputData[AI]->column.nj]
               *(InputData[AI]->focus.zia- InputData[AI]->zoi.zb);
//        r_zi =  abs( InputData[AI]->rays.wa[InputData[AI]->column.nj]
//                    +InputData[AI]->rays.wa[2*InputData[AI]->column.nj]
//                    *(InputData[AI]->focus.zia- InputData[AI]->zoi.zb) );
      else if(ID == 2)
        r_zi =  InputData[AI]->rays.rb_display [InputData[AI]->column.nj]
               +InputData[AI]->rays.rb1_display[InputData[AI]->column.nj]
               *(InputData[AI]->focus.zia- InputData[AI]->zoi.zb);
//        r_zi =  abs( InputData[AI]->rays.wb[InputData[AI]->column.nj]
//                    +InputData[AI]->rays.wb[2*InputData[AI]->column.nj]
//                    *(InputData[AI]->focus.zia- InputData[AI]->zoi.zb) );
      else if(ID == 4)
        r_zi =  InputData[AI]->parpro.theta[InputData[AI]->column.nj]*45.0/atan(1.0);
    }

    //  correct plot range of ray, if required

//  HL 7/3/05
//    if(ID <= 2)
    if(ID == 1)
     r_range =(r_range > fabs(r_zi)) ? r_range : fabs(r_zi);
    else
    {
     r_range =(r_range > fabs(r_zi)) ? r_range : fabs(r_zi);
     r_range =(r_range > 1.0       ) ? r_range : 1.0;
    }

    //  set x and y scales

    xscale = (box.xr-box.xl)/( InputData[AI]->focus.zia -  InputData[AI]->focus.zoa);
    yscale = (box.yb-box.yt)/(2.0*r_range);

    Draw_Inter_Image_And_Aperture_Plane(pCanvas, box, r_range, xscale, yscale, "ray", FS);

    //  set pen's colors for rays and pen's width to 2

//  HL 7/3/05
    if(FD != 6)
    {
      if(ID == 1)      GUIPen(pCanvas, clRed,   2, FS);
      else if(ID == 2) GUIPen(pCanvas, clRed,   2, FS);
      else if(ID == 3) GUIPen(pCanvas, clGreen, 2, FS);
      else if(ID == 4) GUIPen(pCanvas, clGreen, 2, FS);
    }
    else
    {
      if(ID == 1)      GUIPen(pCanvas, clRed,   2, FS);
      else if(ID == 2) GUIPen(pCanvas, clGreen,   2, FS);
      else if(ID == 4) GUIPen(pCanvas, clPurple, 2, FS);
    }

    //  move pen to the starting point:
    // (box_xl, box.yt + (r_range-r0)*yscale))

//  HL 7/3/05
//    if(ID <= 2) r0 = 0.0;
//    else if(ID == 3) r0 = cos( InputData[AI]->parpro.theta[1]);
//    else if(ID == 4) r0 = sin( InputData[AI]->parpro.theta[1]);
    if(ID == 1) r0 = 0.0;
    else if(ID == 2)
     r0 = (FD == 6)? 1.0 : 0.0;
    else
     r0 = 0.0;


    GUIMove(pCanvas, box.xl, box.yt + (r_range-r0)*yscale, FS);

    //  plot the function f(z)

    for(j=1; j <=  InputData[AI]->column.nj; ++j)
    {
        z  = box.xl + ( InputData[AI]->rays.z[j]- InputData[AI]->focus.zoa)*xscale;
        rz = box.yt + (r_range-r[j])*yscale;

        GUIDraw(pCanvas, z, rz, FS);
    }


    if( InputData[AI]->focus.zia >  InputData[AI]->rays.z[ InputData[AI]->column.nj])
    {
        zi   = box.xl + ( InputData[AI]->focus.zia- InputData[AI]->focus.zoa)*xscale;
        rp_zi= box.yt + (r_range-r_zi)*yscale;
//  HL 4/3/05
//        GUIMove(pCanvas, zi, rp_zi, FS);
        GUIDraw(pCanvas, zi, rp_zi, FS);
    }

//  HL 7/3/05
//    if(FD == 6)
    if(FD == 6 && ID <= 2)
    {
        GUIMove(pCanvas, box.xl, box.yt + (r_range+r0)*yscale, FS);

        //  plot the function -f(z)

        for(j=1; j <=  InputData[AI]->column.nj; ++j)
        {
                z  = box.xl + ( InputData[AI]->rays.z[j]- InputData[AI]->focus.zoa)*xscale;
                rz = box.yt + (r_range+r[j])*yscale;

                GUIDraw(pCanvas, z, rz, FS);
        }


        if( InputData[AI]->focus.zia >  InputData[AI]->rays.z[ InputData[AI]->column.nj])
        {
                zi   = box.xl + ( InputData[AI]->focus.zia- InputData[AI]->focus.zoa)*xscale;
                rp_zi= box.yt + (r_range+r_zi)*yscale;
                GUIDraw(pCanvas, zi, rp_zi, FS);
        }
    }

    Write_Ray_Text (pCanvas, box, -r_range, r_range, FD, ID, FS);
}
//---------------------------------------------------------------------------
void Draw_Inter_Image_And_Aperture_Plane
    (TCanvas *pCanvas, const PlotBox& box, double r_range,
     double xscale, double yscale, String ID, int FS)
{
    double zap, rap1, rap2, rap3, rap4;
    double drp1, drp2;

    //  draw zero line

    GUIMove(pCanvas, box.xl, 0.5*(box.yb+box.yt), FS);
    GUIDraw(pCanvas, box.xr, 0.5*(box.yb+box.yt), FS);

    GUIPen(pCanvas, clBlue, 1, FS);

    //  draw real aperture

    if(InputData[AI]->focus.nap == 1)
    {
        zap  = box.xl + (InputData[AI]->focus.zap - InputData[AI]->focus.zoa)*xscale;
        drp1 = (ID == "ray") ? 0.2 : 0.02;
        drp2 = (ID == "ray") ? 0.5 : 0.05;
        rap1 = box.yt + (r_range-drp1*r_range)*yscale;
        rap2 = box.yt + (r_range-drp2*r_range)*yscale;
        rap3 = box.yt + (r_range+drp1*r_range)*yscale;
        rap4 = box.yt + (r_range+drp2*r_range)*yscale;

        GUIMove(pCanvas, zap, rap1, FS);
        GUIDraw(pCanvas, zap, rap2, FS);
        GUIMove(pCanvas, zap, rap3, FS);
        GUIDraw(pCanvas, zap, rap4, FS);
    }

    //  draw intermediate image plane

    if(InputData[AI]->focus.mcr > 1)
    {
        for(int j=1; j < InputData[AI]->focus.mcr; ++ j)
        {
            zap  = box.xl + (InputData[AI]->focus.zcr[j] - InputData[AI]->focus.zoa)*xscale;
            drp1 = (ID == "ray") ? 0.2 : 0.05;
            rap1 = box.yt + (r_range-drp1*r_range)*yscale;
            rap2 = box.yt + (r_range+drp1*r_range)*yscale;

            GUIMove(pCanvas, zap, rap1, FS);
            GUIDraw(pCanvas, zap, rap2, FS);
        }
    }

    pCanvas->Pen->Color = clBlack;
}
//---------------------------------------------------------------------------
void  Write_Box_Title (TCanvas *pCanvas, int width, int yp, String title, int FS)
{
    int size = GUIFont(pCanvas, clBlack, 8, "Courier New", FS);
    int xt_offset = (int)( 0.5*(width - (title.Length())*size) );
    GUIWrite(pCanvas, xt_offset, yp, title, FS);
}
//---------------------------------------------------------------------------
void  Write_Ray_Text
    (TCanvas *pCanvas, const PlotBox &box, double r_min, double r_max,
     int FD, int ID, int FS)
{
    char c_min[30], c_max[30];
    int  xt, yt, xc_min, xc_max, yc_min, yc_max;

    //  write z min and max

    sprintf(c_min, "%8.2lf", InputData[AI]->focus.zoa*1.e3);
    sprintf(c_max, "%8.2lf", InputData[AI]->focus.zia*1.e3);

    xt     = (int)( 0.5*(box.xl+box.xr) );
    yt     = box.yb+2;

    int xos1 = (box.xr - box.xl)/20;

    xc_min = box.xl-xos1;
    xc_max = box.xr-xos1;

    int font_size = 7;

    GUIFont(pCanvas, clBlack, font_size, "Courier New", FS);

    GUIWrite(pCanvas, xc_min, yt, c_min, FS);
    GUIWrite(pCanvas, xc_max, yt, c_max, FS);
    GUIWrite(pCanvas, xt, yt, "z(mm)",   FS);

    //  write f min and max

    sprintf(c_min, "%8.2e", r_min);
    sprintf(c_max, "%8.2e", r_max);

    xos1 = (box.xr - box.xl)/9;
    xt     = box.xl - xos1;
    if(xt <0) xt = 0;
    yt     = (int)( 0.5*(box.yb+box.yt) ) - 4;
    yc_min = box.yb-8;
    yc_max = box.yt-4;

    GUIWrite(pCanvas, xt, yc_max, c_max, FS);
    GUIWrite(pCanvas, xt, yc_min, c_min, FS);

    if(FD == 6)
    {
        if(ID == 1)
        {
           GUIFont(pCanvas, clRed, font_size, "Courier New", FS);
//  HL 7/3/05
//            GUIWrite(pCanvas, xt, yt, "xa(z)", FS);
            GUIWrite(pCanvas, xt, yt, "ra(z)", FS);
        }
        else if(ID == 2)
        {
          GUIFont(pCanvas, clGreen, font_size, "Courier New", FS);
//  HL 7/3/05
//            GUIWrite(pCanvas, xt, yt, "ya(z)", FS);
            GUIWrite(pCanvas, xt, yt, "rb(z)", FS);
        }
        else if(ID == 3)
        {
          GUIFont(pCanvas, clBlue, font_size, "Courier New", FS);
//  HL 7/3/05
//            GUIWrite(pCanvas, xt, yt, "xb(z)", FS);
            GUIWrite(pCanvas, xt, yt, "rp(z)", FS);
        }
        else if(ID == 4)
        {
           GUIFont(pCanvas, clPurple, font_size, "Courier New", FS);
//  HL 7/3/05
//            GUIWrite(pCanvas, xt, yt, "yb(z)", FS);
            GUIWrite(pCanvas, xt, yt-6, "IR(z)", FS);
            GUIWrite(pCanvas, xt, yt+6, "(deg)", FS);
        }
    }
    else if(FD == 7)
    {
        if(ID == 1)
        {
            GUIFont(pCanvas, clRed, font_size, "Courier New", FS);
            GUIWrite(pCanvas, xt, yt, "xm(z)", FS);
        }
        else if(ID == 2)
        {
            GUIFont(pCanvas, clRed, font_size, "Courier New", FS);
            GUIWrite(pCanvas, xt, yt, "ym(z)", FS);
        }
    }
    else if(FD == 8)
    {
        if(ID == 1)
        {
            GUIFont(pCanvas, clRed, font_size, "Courier New", FS);
            GUIWrite(pCanvas, xt, yt, "xs(z)", FS);
        }
        else if(ID == 2)
        {
            GUIFont(pCanvas, clRed, font_size, "Courier New", FS);
            GUIWrite(pCanvas, xt, yt, "ys(z)", FS);
        }
    }
    else if(FD == 9)
    {
        if(ID == 1)
        {
            GUIFont(pCanvas, clRed, font_size, "Courier New", FS);
            GUIWrite(pCanvas, xt, yt, "xt(z)", FS);
        }
        else if(ID == 2)
        {
            GUIFont(pCanvas, clRed, font_size, "Courier New", FS);
            GUIWrite(pCanvas, xt, yt, "yt(z)", FS);
        }
    }
}
//---------------------------------------------------------------------------
void Plot_Field_and_Rays(TImage* Image1, String caption, int ID, int kc, int FS)
{
    static int width, height;
    int     i_num, jp;
    double* f_plot;
    String  message = "", title;

    AI = OpticsAber->FindIndexOfActiveFile();

    if(ID == 1 && InputData[AI]->column.nlev == 0)
        message = ": No electrostatic lens in the column";
    if(ID == 2 && InputData[AI]->column.nleb == 0)
        message = ": No magnetic lens in the column";
    if(ID == 3 && InputData[AI]->column.ndem == 0)
        message = ": No main deflector in the column";
    if(ID == 4 && InputData[AI]->column.ndes == 0)
        message = ": No sub deflector in the column";
    if(ID == 5 && InputData[AI]->column.ndet == 0)
        message = ": No tertiary deflector in the column";
    if(ID == 7 && InputData[AI]->column.ndem == 0)
        message = ": No main deflection ray in the column";
    if(ID == 8 && InputData[AI]->column.ndes == 0)
        message = ": No sub deflection ray in the column";
    if(ID == 9 && InputData[AI]->column.ndet == 0)
        message = ": No tertiary deflection ray in the column";

    if(message != "")
    {
        if(InputData[AI]->Panel6->Caption == "")
        {
                InputData[AI]->ScrollBox2->Visible = false;
                InputData[AI]->Panel2->Visible = false;
                InputData[AI]->Panel6->Visible = false;
        }
        throw Exception(message);
    }

    if(ID == 1)
        InputData[AI]->Panel6->Caption = "Electrostatic Lens Field Function";

    if(ID == 2)
        InputData[AI]->Panel6->Caption = "Magnetic Lens Field Function";

    if(ID == 3)
        InputData[AI]->Panel6->Caption = "Main-Field Deflection Field Function";

    if(ID == 4)
        InputData[AI]->Panel6->Caption = "Sub-Field Deflection Field Function";

    if(ID == 5)
        InputData[AI]->Panel6->Caption = "Tertiary-Field Deflection Field Function";

    if(ID == 6)
//  HL 7/3/05
//                InputData[AI]->Panel6->Caption = "Focusing and Field Rays";
                InputData[AI]->Panel6->Caption = "Fundamental Rays and Image Rotation Angle";

    if(ID == 7)
        InputData[AI]->Panel6->Caption = "Main-Field Deflection Ray";

    if(ID == 8)
        InputData[AI]->Panel6->Caption = "Sub-Field Deflection Ray";

    if(ID == 9)
        InputData[AI]->Panel6->Caption = "Tertiary-Field Deflection Ray";

    InputData[AI]->Panel6->Visible = true;

    if(ID <= 5) f_plot = new double[InputData[AI]->column.nj+1];
    else        f_plot = new double[2*InputData[AI]->column.nj+1];

    width  = Image1->Width;
    height = Image1->Height;

    TCanvas *pCanvas = Image1->Canvas;

    //  set and draw plot box

    TRect NewRect = Rect(0, 0, width, height);
    if(kc == 1)
        pCanvas->Brush->Color = clWhite;
    else
        pCanvas->Brush->Color = clBtnFace;
    pCanvas->FillRect(NewRect);

    Set_Plot_Box (Image1, box, ID, FS);
    Draw_Plot_Box (pCanvas,  box[0], 0, FS);

    Write_Box_Title(pCanvas, width, 4, title, FS);

    //  set the number, i_num, of the functions to be plotted

    if(ID == 1) i_num = 3;
    else if(ID != 2 && ID <= 6) i_num = 4;
    else if(ID == 2 ||(ID >= 7 && ID <=9)) i_num = 2;

    //  plot field or ray functions

    Plot_Chosen_Field_or_Ray(pCanvas, ID, i_num, f_plot, FS);

    delete[] f_plot;

    Image1->Update();

    Image1->Visible = true;
    Image1->Enabled = true;
    Image1->Transparent = false;
}
//---------------------------------------------------------------------------
void Plot_Chosen_Field_or_Ray
    (TCanvas *pCanvas, int ID, int i_num, double f_plot[], int FS)
{
    int     i, j, n;
    double  va, sva, p_max;
    Complex wa, wb, wd, wa1i, wbi, wdi, w1;

//  HL 7/3/05
    double dzo = InputData[AI]->zoi.za - InputData[AI]->focus.zmin;
    double dzi = InputData[AI]->focus.zmax - InputData[AI]->zoi.zb;

    double* z  = new double[InputData[AI]->column.nj+2];
    double* ra = new double[InputData[AI]->column.nj+2];
    double* rb = new double[InputData[AI]->column.nj+2];
    double* fp_plot[10];

    for(i=0; i <= 9; ++i)
        fp_plot[i] = new double[InputData[AI]->column.nj+2];


    w1 = Complex(1.0, 0.0);
    for(i=1; i <= i_num; ++i)
    {
         Draw_Plot_Box (pCanvas,  box[i], i, FS);

        if(ID == 1)
            for(j=1; j <= InputData[AI]->column.nj; ++j)
            {
                va =  InputData[AI]->lfield.va[j];
                if(i == 1)      f_plot[j] = va;
                else if(i == 2) f_plot[j] =  InputData[AI]->lfield.va1[j]*va;
                else if(i == 3) f_plot[j] =  InputData[AI]->lfield.va2[j]*va;
                else if(i == 4) f_plot[j] =  InputData[AI]->lfield.va3[j]*va;
                else if(i == 5) f_plot[j] =  InputData[AI]->lfield.va4[j]*va;
            }
        else if(ID == 2)
            for(j=1; j <= InputData[AI]->column.nj; ++j)
            {
                sva =  sqrt(InputData[AI]->lfield.va[j]);
                if(i == 1)      f_plot[j] =  InputData[AI]->lfield.b[j];
                else if(i == 2) f_plot[j] =  InputData[AI]->lfield.b1[j]*sva;
                else if(i == 3) f_plot[j] =  InputData[AI]->lfield.b2[j]*sva;
                else if(i == 4) f_plot[j] =  InputData[AI]->lfield.b3[j]*sva;
            }
        else if(ID == 3)
            for(j=1; j <= InputData[AI]->column.nj; ++j)
            {
                sva =  (InputData[AI]->type.nmain == "magdef") ?
                        sqrt(InputData[AI]->lfield.va[j]) : InputData[AI]->lfield.va[j];
                wdi = (OpticsAber->AberrationEffect->Enabled == false) ?
                       w1 : InputData[AI]->image.wmi;

                if(i == 1)
                {
                      f_plot[j] =  real(InputData[AI]->dfield.wd1[j]*wdi)*sva;
                      if(fabs(f_plot[j]) < 1.e-8*fabs(imag(InputData[AI]->dfield.wd1[j]*wdi))*sva)
                        f_plot[j] = 0.0;
                }
                else if(i == 2)
                {
                    f_plot[j] =  imag(InputData[AI]->dfield.wd1[j]*wdi)*sva;
                      if(fabs(f_plot[j]) < 1.e-8*fabs(real(InputData[AI]->dfield.wd1[j]*wdi))*sva)
                        f_plot[j] = 0.0;
                }
                else if(i == 3)
                {
                    f_plot[j] =  real(InputData[AI]->dfield.wd3[j]*conj(wdi))*sva;
                      if(fabs(f_plot[j]) < 1.e-8*fabs(imag(InputData[AI]->dfield.wd3[j]*conj(wdi)))*sva)
                        f_plot[j] = 0.0;
                }
                else if(i == 4)
                {
                    f_plot[j] =  imag(InputData[AI]->dfield.wd3[j]*conj(wdi))*sva;
                      if(fabs(f_plot[j]) < 1.e-8*fabs(real(InputData[AI]->dfield.wd3[j]*conj(wdi)))*sva)
                        f_plot[j] = 0.0;
                }
            }
        else if(ID == 4)
            for(j=1; j <= InputData[AI]->column.nj; ++j)
            {
                sva =  (InputData[AI]->type.nsub == "magdef") ?
                        sqrt(InputData[AI]->lfield.va[j]) : InputData[AI]->lfield.va[j];
                wdi = (OpticsAber->AberrationEffect->Enabled == false) ?
                       w1 : InputData[AI]->image.wsi;

                if(i == 1)
                {
                      f_plot[j] =  real(InputData[AI]->dfield.wf1[j]*wdi)*sva;
                      if(fabs(f_plot[j]) < 1.e-8*fabs(imag(InputData[AI]->dfield.wf1[j]*wdi))*sva)
                        f_plot[j] = 0.0;
                }
                else if(i == 2)
                {
                    f_plot[j] =  imag(InputData[AI]->dfield.wf1[j]*wdi)*sva;
                      if(fabs(f_plot[j]) < 1.e-8*fabs(real(InputData[AI]->dfield.wf1[j]*wdi))*sva)
                        f_plot[j] = 0.0;
                }
                else if(i == 3)
                {
                    f_plot[j] =  real(InputData[AI]->dfield.wf3[j]*conj(wdi))*sva;
                      if(fabs(f_plot[j]) < 1.e-8*fabs(imag(InputData[AI]->dfield.wf3[j]*conj(wdi)))*sva)
                        f_plot[j] = 0.0;
                }
                else if(i == 4)
                {
                    f_plot[j] =  imag(InputData[AI]->dfield.wf3[j]*conj(wdi))*sva;
                      if(fabs(f_plot[j]) < 1.e-8*fabs(real(InputData[AI]->dfield.wf3[j]*conj(wdi)))*sva)
                        f_plot[j] = 0.0;
                }
            }
        else if(ID == 5)
            for(j=1; j <= InputData[AI]->column.nj; ++j)
            {
                sva =  (InputData[AI]->type.ntert == "magdef") ?
                        sqrt(InputData[AI]->lfield.va[j]) : InputData[AI]->lfield.va[j];
                wdi = (OpticsAber->AberrationEffect->Enabled == false) ?
                       w1 : InputData[AI]->image.wti;

                if(i == 1)
                {
                      f_plot[j] =  real(InputData[AI]->dfield.wh1[j]*wdi)*sva;
                      if(fabs(f_plot[j]) < 1.e-8*fabs(imag(InputData[AI]->dfield.wh1[j]*wdi))*sva)
                        f_plot[j] = 0.0;
                }
                else if(i == 2)
                {
                    f_plot[j] =  imag(InputData[AI]->dfield.wh1[j]*wdi)*sva;
                      if(fabs(f_plot[j]) < 1.e-8*fabs(real(InputData[AI]->dfield.wh1[j]*wdi))*sva)
                        f_plot[j] = 0.0;
                }
                else if(i == 3)
                {
                    f_plot[j] =  real(InputData[AI]->dfield.wh3[j]*conj(wdi))*sva;
                      if(fabs(f_plot[j]) < 1.e-8*fabs(imag(InputData[AI]->dfield.wh3[j]*conj(wdi)))*sva)
                        f_plot[j] = 0.0;
                }
                else if(i == 4)
                {
                    f_plot[j] =  imag(InputData[AI]->dfield.wh3[j]*conj(wdi))*sva;
                      if(fabs(f_plot[j]) < 1.e-8*fabs(real(InputData[AI]->dfield.wh3[j]*conj(wdi)))*sva)
                        f_plot[j] = 0.0;
                }
            }
        else if(ID == 6)
        {
//  HL 7/3/05
            if(i == 3)
            {
                z[0]  = InputData[AI]->focus.zmin;
                ra[0] = InputData[AI]->rays.ra[1] - InputData[AI]->rays.ra1[1]*dzo;
                rb[0] = InputData[AI]->rays.rb_display[1] - InputData[AI]->rays.rb1_display[1]*dzo;
//                rb[0] = abs(InputData[AI]->rays.wb[1] - InputData[AI]->rays.wb[InputData[AI]->column.nj+1]*dzo);


                for (j=1; j <= InputData[AI]->column.nj; ++j)
                {
                        z [j] = InputData[AI]->rays.z[j];
                        ra[j] = InputData[AI]->rays.ra[j];
                        rb[j] = InputData[AI]->rays.rb_display[j];
//                        rb[j] = abs(InputData[AI]->rays.wb[j]);
                }

                n     = InputData[AI]->column.nj+1;
                z[n]  = InputData[AI]->focus.zmax;
                ra[n] = InputData[AI]->rays.ra[InputData[AI]->column.nj] + InputData[AI]->rays.ra1[InputData[AI]->column.nj]*dzi;
                rb[n] = InputData[AI]->rays.rb_display[InputData[AI]->column.nj] + InputData[AI]->rays.rb1_display[InputData[AI]->column.nj]*dzi;
//                rb[n] = abs(InputData[AI]->rays.wb[InputData[AI]->column.nj] + InputData[AI]->rays.wb[2*InputData[AI]->column.nj]*dzi);

                Set_Same_Scale_For_Ray_Pencils(ra, rb, n, &p_max);

                double ra_max = 0.0;
                double rb_max = 0.0;

                double fract = 0.5;
                double factor;

                for (j=0; j <= n; ++j)
                {
                        if (fabs(ra[j]) > ra_max)  ra_max = fabs(ra[j]);
                        if (fabs(rb[j]) > rb_max)  rb_max = fabs(rb[j]);
                }

                if(ra_max == 0.0) factor = 0.0;
                else
                factor = fract * rb_max / ra_max;

                for (j=0; j <= n; ++j)
                {
//                        fp_plot[j][1] = rb[j] + factor*ra[j];
//                        fp_plot[j][2] = rb[j];
//                        fp_plot[j][3] = rb[j] - factor*ra[j];

//                        fp_plot[j][4] = -fp_plot[j][1];
//                        fp_plot[j][5] = -fp_plot[j][2];
//                        fp_plot[j][6] = -fp_plot[j][3];

//                        fp_plot[j][7] = factor*ra[j];
//                        fp_plot[j][8] = 0.0;
//                        fp_plot[j][9] = factor*ra[j];

                        fp_plot[1][j] = rb[j] + factor*ra[j];
                        fp_plot[2][j] = rb[j];
                        fp_plot[3][j] = rb[j] - factor*ra[j];

                        fp_plot[4][j] = -fp_plot[1][j];
                        fp_plot[5][j] = -fp_plot[2][j];
                        fp_plot[6][j] = -fp_plot[3][j];

                        fp_plot[7][j] = factor*ra[j];
                        fp_plot[8][j] = 0.0;
                        fp_plot[9][j] = -factor*ra[j];
                }
            }
            else
             for(j=1; j <= 2*InputData[AI]->column.nj; ++j)
             {
//  HL 7/3/05
//                wa =  InputData[AI]->rays.wa[j];
//                wb =  InputData[AI]->rays.wb[j];

//                wa1i = (OpticsAber->AberrationEffect->Enabled == false) ?
//                       w1 : InputData[AI]->image.wa1i;
//                wbi = (OpticsAber->AberrationEffect->Enabled == false) ?
//                       w1 : InputData[AI]->image.wbi;
//                if(i == 1)      f_plot[j] = real(wa*wa1i);
//                else if(i == 2) f_plot[j] = imag(wa*wa1i);
//                else if(i == 3) f_plot[j] = real(wb*wbi);
//                else if(i == 4) f_plot[j] = imag(wb*wbi);

//                if(i == 1)      f_plot[j] = abs(wa*wa1i);
//                else if(i == 2) f_plot[j] = abs(wb*wbi);

                if(i == 1)      f_plot[j] = InputData[AI]->rays.ra[j];
                else if(i == 2) f_plot[j] = InputData[AI]->rays.rb_display[j];
                else if(i == 4)
                {
                  if (j <= InputData[AI]->column.nj) f_plot[j] = InputData[AI]->parpro.theta[j]*45.0/atan(1.0);
                  else f_plot[j] = 0.0;
                }
            }
        }
        else if(ID == 7)
            for(j=1; j <= 2*InputData[AI]->column.nj; ++j)
            {
                wd =  InputData[AI]->rays.wm[j];
                wdi = (OpticsAber->AberrationEffect->Enabled == false) ?
                       w1 : InputData[AI]->image.wmi;

                if(i == 1)      f_plot[j] = real(wd*wdi);
                else if(i == 2) f_plot[j] = imag(wd*wdi);
            }
        else if(ID == 8)
            for(j=1; j <= 2*InputData[AI]->column.nj; ++j)
            {
                wd =  InputData[AI]->rays.ws[j];
                wdi = (OpticsAber->AberrationEffect->Enabled == false) ?
                       w1 : InputData[AI]->image.wsi;

                if(i == 1)      f_plot[j] = real(wd*wdi);
                else if(i == 2) f_plot[j] = imag(wd*wdi);
            }
        else if(ID == 9)
            for(j=1; j <= 2*InputData[AI]->column.nj; ++j)
            {
                wd =  InputData[AI]->rays.wt[j];
                wdi = (OpticsAber->AberrationEffect->Enabled == false) ?
                       w1 : InputData[AI]->image.wti;

                if(i == 1)      f_plot[j] = real(wd*wdi);
                else if(i == 2) f_plot[j] = imag(wd*wdi);
            }


        //  plot field function and rays

        if(ID <= 5) Plot_Field_Function(pCanvas,  box[i], f_plot, i, ID, FS);
        else
        {
//  HL 7/3/05
                if(ID == 6 && i == 3)
                        Plot_Pencil_Rays (pCanvas,  box[i], z, fp_plot, p_max, ID, i, FS);
                else
                        Plot_Rays(pCanvas,  box[i], f_plot, ID, i, FS);
        }
    }

    delete[] z;
    delete[] ra;
    delete[] rb;

    for(i=0; i <= 9; ++i) delete[] fp_plot[i];
}
//---------------------------------------------------------------------------
void Plot_Original_Fields(TImage* Image1, TRichEdit* RichEdit1, String fname,
                          String caption, int ID, int kc, int FS)
{
    int     width, height, i_num;
    String  title, unitv, InDataS[251];

    AI = OpticsAber->FindIndexOfActiveFile();

    //  set the number, i_num, of the functions to be plotted

    if(ID == 1)
    {
        unitv = RichEdit1->Lines->Strings[10];
        i_num = Set_Substrings(unitv, InDataS)-1;
    }
    else if(ID == 2 || ID == 10) i_num = 1;
    else i_num = 2;


    TCanvas *pCanvas = Image1->Canvas;

    //  set and draw plot box

    width = Image1->Width;
    height= Image1->Height;

    TRect NewRect = Rect(0, 0, width, height);
    if(kc == 1)
        pCanvas->Brush->Color = clWhite;
    else
        pCanvas->Brush->Color = clBtnFace;
    pCanvas->FillRect(NewRect);

    Set_Plot_Box(Image1, box, ID, FS);
    Draw_Plot_Box (pCanvas,  box[0], 0, FS);

    Set_Original_Field_Plot_Box (box, width, height);

    Write_Box_Title(pCanvas, width, 4, title, FS);

    //  plot field or ray functions

    Plot_Chosen_Original_Field(pCanvas, fname, ID, i_num, FS);

    Image1->Visible = true;
    Image1->Enabled = true;
    Image1->Transparent = false;
}
//---------------------------------------------------------------------------
void  Set_Original_Field_Plot_Box(PlotBox box[], int Width, int Height)
{
    double box_w, box_h;

    box[0].xl = 0.0;
    box[0].yt = 0.0;
    box[0].xr = (double)Width -2.0;
    box[0].yb = (double)Height-2.0;

    box_w = 0.8*(double)Width;
    box_h = 0.8*(double)Height;

    box[1].xl = 0.5*Width -0.5*box_w;
    box[1].yt = 0.5*Height-0.5*box_h;
    box[1].xr = box[1].xl + box_w;
    box[1].yb = box[1].yt + box_h;
}
//---------------------------------------------------------------------------
void Plot_Chosen_Original_Field
    (TCanvas *pCanvas, String fname, int ID, int i_num, int FS)
{
    int     i, nf;
    double  *z_plot, *f_plot;

    EleLens ele_lens;
    MagLens mag_lens;
    Deflector defl;

    if(ID == 1 || ID == 10)
    {
        ele_lens.Set_FileName(fname);
        ele_lens.Set_zlv(0.0);
        ele_lens.Set_scalv(1.0);
        ele_lens.Set_nelec(i_num);
        ele_lens.Read_unitV(1);

        nf = ele_lens.Get_nv();
    }
    else if(ID == 2)
    {
        mag_lens.Set_FileName(fname);
        mag_lens.Set_zlb(0.0);
        mag_lens.Set_amlb(1.0);
        mag_lens.Set_scalb(1.0);
        mag_lens.Read_B(1);

        nf = mag_lens.Get_nb();
    }
    else if(ID == 3 || ID == 4)
    {
        defl.Set_FileName(fname);
        defl.Set_zdef(0.0);
        defl.Set_rsdef(1.0);
        defl.Set_scadef(1.0);
        defl.Read_Deflection_Functions(1);
        nf = defl.Get_nd();
    }

    z_plot = new double[nf+1];
    f_plot = new double[nf+1];


    Draw_Plot_Box (pCanvas, box[1], 1, FS);

    for(i=1; i <= i_num; ++i)
    {
        if(ID == 1 || ID == 10)
            ele_lens.Set_unitV_To_Position(i, z_plot, f_plot);
        else if(ID == 2)
            mag_lens.Set_B_To_Position(z_plot, f_plot);
        else if(ID == 3 || ID == 4)
            defl.Set_Deflection_Functions_To_Position(i, z_plot, f_plot);

        //  plot original field function

        Plot_Original_Field_Function
        (pCanvas, box[1], z_plot, f_plot, nf, i, ID, FS);
    }

    delete[] z_plot;
    delete[] f_plot;
}
//---------------------------------------------------------------------------
void  Plot_Original_Field_Function
    (TCanvas *pCanvas, const PlotBox& box, double z[], double f[],
     int nf, int i, int ID, int FS)
{
    int    j;
    double z1, z2, f1, f2, f_j1, f_j2;
    double xscale, yscale, zp, fz, z_min, z_max, f_min, f_max;

    z_min = z[1];
    z_max = z[nf];
    f_min = f_max = f[1];
    for(j=2; j <=  nf; ++j)
    {
        if(f[j] > f_max) f_max = f[j];
        if(f[j] < f_min) f_min = f[j];
    }

    if(InputData[AI]->Reset_axf_Picture)
    {
        z_min = InputData[AI]->z_min;
        z_max = InputData[AI]->z_max;

//        if(i == 1)
//        {
          f_min = InputData[AI]->f_min;
          f_max = InputData[AI]->f_max;
//        }
//        else if(i == 2)
        if( (InputData[AI]->LensDef.Pos("Def") || InputData[AI]->LensDef.Pos("BIO") || InputData[AI]->LensDef.Pos("CDM")) && i == 2)
        {
          f_min = InputData[AI]->f3_min;
          f_max = InputData[AI]->f3_max;
        }
    }


    InputData[AI]->z_min_disp = z_min;
    InputData[AI]->z_max_disp = z_max;

    if(i == 1)
    {
      InputData[AI]->f_min_disp = f_min;
      InputData[AI]->f_max_disp = f_max;
    }
    else if(i == 2)
    {
      InputData[AI]->f3_min_disp = f_min;
      InputData[AI]->f3_max_disp = f_max;
    }


    if(f_min == 0.0 && f_max == 0.0) return;

    //  set x and y scales

//    xscale = (box.xr-box.xl)/(z[nf] -  z[1]);
    xscale = (box.xr-box.xl)/(z_max-z_min);
    yscale = (box.yb-box.yt)/(f_max-f_min);

    //  set pen's color and width to 2

    if(i == 1)      GUIPen(pCanvas, clRed,    2, FS);
    else if(i == 2) GUIPen(pCanvas, clGreen,  2, FS);
    else if(i == 3) GUIPen(pCanvas, clBlue,   2, FS);
    else if(i == 4) GUIPen(pCanvas, clYellow, 2, FS);
    else if(i == 5) GUIPen(pCanvas, clPurple, 2, FS);
    else            GUIPen(pCanvas, clLime,   2, FS);

    //  move pen to the starting point:
    // (box_xl, box_yt + (f_max-f[1])*yscale)

    GUIMove(pCanvas, box.xl, box.yt + (f_max-f[1])*yscale, FS);

    if(InputData[AI]->Reset_axf_Picture)
    {
        if(z_min > z[1])
        {
                for(j=2; j <=  nf; ++j)
                if(z[j] < z_min)
                        continue;
                else if(z[j] == z_min)
                {
                        f_j1 = f[j];
                        break;
                }
                else
                {
                        z1 = z[j-1];
                        f1 = f[j-1];
                        z2 = z[j];
                        f2 = f[j];
                        f_j1 = f1 + (f2-f1)/(z2-z1)*(z_min-z1);
                        break;
                }
        }

        if(z_max < z[nf])
        {
                for(j=2; j <=  nf; ++j)
                if(z[j] < z_max)
                        continue;
                else if(z[j] == z_max)
                {
                        f_j2 = f[j];
                        break;
                }
                else
                {
                        z1 = z[j-1];
                        f1 = f[j-1];
                        z2 = z[j];
                        f2 = f[j];
                        f_j2 = f1 + (f2-f1)/(z2-z1)*(z_max-z1);
                        break;
                }
        }

        GUIMove(pCanvas, box.xl, box.yt + (f_max-f_j1)*yscale, FS);
    }

    //  plot the function f(z)

    for(j=2; j <=  nf; ++j)
    {
        if(z[j] < z_min || z[j] > z_max) continue;

        zp = box.xl + ( z[j]- z_min)*xscale;
        fz = box.yt + (f_max-f[j])*yscale;
        GUIDraw(pCanvas, zp, fz, FS);
    }

    if(InputData[AI]->Reset_axf_Picture)
        GUIDraw(pCanvas, box.xl+ (z_max- z_min)*xscale, box.yt + (f_max-f_j2)*yscale, FS);


    Write_Original_Field_Text
        (pCanvas, box, z_min, z_max, f_min, f_max, i, ID, FS);
}
//---------------------------------------------------------------------------
void Write_Original_Field_Text
    (TCanvas *pCanvas, const PlotBox &box,
     double z_min, double z_max, double r_min, double r_max,
     int i, int ID, int FS)
{
    char c_min[30], c_max[30];
    int  xt, yt, xc_min, xc_max, yc_min, yc_max;

    //  write z min and max

    sprintf(c_min, "%8.2lf", z_min*1.e3);
    sprintf(c_max, "%8.2lf", z_max*1.e3);

    xt     = (int)( 0.5*(box.xl+box.xr) );
    yt     = box.yb+2;
    xc_min = box.xl-30;
    xc_max = box.xr-30;

    GUIFont(pCanvas, clBlack, 7, "Courier New", FS);

    GUIWrite(pCanvas, xc_min, yt, c_min, FS);
    GUIWrite(pCanvas, xc_max, yt, c_max, FS);
    GUIWrite(pCanvas, xt, yt, "z(mm))", FS);

    //  write f min and max

    sprintf(c_min, "%8.2e", r_min);
    sprintf(c_max, "%8.2e", r_max);

    int xos1 = (box.xr - box.xl)/10;
    int xos2 = (box.xr - box.xl)/100;

    xt     = (i == 1) ? (box.xl - xos1) : (box.xr + xos2);
    yt     = (int)( 0.5*(box.yb+box.yt) )-20;
    yc_min = box.yb-15;
    yc_max = box.yt-4;

    if(ID == 1 && i == 1 || ID > 1)
    {
        GUIWrite(pCanvas, xt, yc_max, c_max, FS);
        GUIWrite(pCanvas, xt, yc_min, c_min, FS);
    }

    if(ID == 1 && i == 1)
    {
       GUIWrite(pCanvas, xt, yt, "V(z)", FS);
       GUIWrite(pCanvas, xt, yt+15, "(Volts)", FS);
    }
    else if(ID == 2)
    {
        GUIFont(pCanvas, clRed, 7, "Courier New", FS);
        GUIWrite(pCanvas, xt, yt, "B(z)", FS);
        GUIWrite(pCanvas, xt, yt+15, "(Teslas)", FS);
    }
    else if(ID == 3)
    {
        if(i == 1)
        {
            GUIFont(pCanvas, clRed, 7, "Courier New", FS);
            GUIWrite(pCanvas, xt, yt, "D1(z)", FS);
            GUIWrite(pCanvas, xt, yt+15, "(Teslas)", FS);
        }
        else if(i == 2)
        {
            GUIFont(pCanvas, clGreen, 7, "Courier New", FS);
            GUIWrite(pCanvas, xt, yt, "D3(z)", FS);
            GUIWrite(pCanvas, xt, yt+15, "(T/m**2)", FS);
        }
    }
    else if(ID == 4)
    {
        if(i == 1)
        {
            GUIFont(pCanvas, clRed, 7, "Courier New", FS);
            GUIWrite(pCanvas, xt, yt, "F1(z)", FS);
            GUIWrite(pCanvas, xt, yt+15, "(V/m)", FS);
        }
        else if(i == 2)
        {
           GUIFont(pCanvas, clGreen, 7, "Courier New", FS);
            GUIWrite(pCanvas, xt, yt, "F3(z)", FS);
            GUIWrite(pCanvas, xt, yt+15, "(V/m**3)", FS);
        }
    }
}
//---------------------------------------------------------------------------
void Plot_FEM_Mesh(TImage* Image1, int kc, int FS)
{
    int     width, height, nmax;
    String  title, caption = "Finite Element Mesh -";

    AI = OpticsAber->FindIndexOfActiveFile();


    Initialize_AberGRA_Memory ();
    Set_FEM_Mesh();

    TCanvas *pCanvas = Image1->Canvas;

    //  set and draw plot box

    Image1->Visible = true;
    Image1->Enabled = true;
    Image1->Transparent = false;

    width = Image1->Width;
    height= Image1->Height;


    TRect NewRect = Rect(0, 0, width, height);
    pCanvas->Brush->Color = clWhite;
    pCanvas->FillRect(NewRect);


    nmax = InputData[AI]->mesh.j1*InputData[AI]->mesh.i1;

    mesh_gra.z = new double[nmax+1];
    mesh_gra.r = new double[nmax+1];

    Set_Mesh_Plot_Box(Image1, box, FS);
    Draw_Plot_Box(pCanvas,  box[0], 0, FS);

    //  set FEM mesh graph

    Set_Mesh_Graph(width, height);

    Write_Box_Title(pCanvas, width, 4, title, FS);

    Plot_Mesh_Graph(pCanvas, FS);

    Draw_Mesh_Scale_Bar(pCanvas, width, height,
                        InputData[AI]->Zoom1_H,  InputData[AI]->Zoom1_V, FS);


//    Free_Mesh_Memory();
//    Free_FieldCOM_Memory ();
    Free_AberGRA_Memory ();
}
//---------------------------------------------------------------------------
/*
void Plot_FEM_Mesh(TForm* Image1)
{
    int     width, height, nmax;
    String  title, caption = "Finite Element Mesh -";

    AI = OpticsAber->FindIndexOfActiveFile();

    Set_FEM_Mesh();

    TCanvas *pCanvas = Image1->Canvas;

    //  set and draw plot box

    width = Image1->Width;
    height= Image1->Height;


    TRect NewRect = Rect(0, 0, width, height);
    pCanvas->Brush->Color = clWhite;
    pCanvas->FillRect(NewRect);


    nmax = mesh.j1*mesh.i1;

    mesh_gra.z = new double[nmax+1];
    mesh_gra.r = new double[nmax+1];

    Set_Mesh_Plot_Box(box);
//    Draw_Plot_Box(pCanvas,  box[0], 0);

    //  set FEM mesh graph

    Set_Mesh_Graph(width, height);

    Write_Box_Title(pCanvas, width, 4, title);

    Plot_Mesh_Graph(pCanvas);

    Draw_Mesh_Scale_Bar(pCanvas, width, height);

//    MeshPlot[AI]->BringToFront();

}
*/
//---------------------------------------------------------------------------
void Set_Mesh_Plot_Box(TImage* Image1, PlotBox box[], int FS)
{
    int width, height, kmax;
    double zm_min, zm_max, rm_min, rm_max;
    double z_range, r_range;

    //  set box for plot

    width  = Image1->Width;
    height = Image1->Height;

    box[0].xl = 0.0;
    box[0].yt = 0.0;
    box[0].xr = (double)width;
    box[0].yb = (double)height;

    //  z and r ranges of mash and the max. of them

//    z_range = InputData[AI]->node[InputData[AI]->mesh.j1*InputData[AI]->mesh.i1].z - InputData[AI]->node[1].z;
//    r_range = InputData[AI]->node[1].r;


    kmax = InputData[AI]->mesh.j1*InputData[AI]->mesh.i1;

    zm_min = InputData[AI]->node[1].z;
    zm_max = InputData[AI]->node[kmax].z;
    rm_min = 0;
    rm_max = InputData[AI]->node[1].r;

    if(InputData[AI]->Reset_Mesh_Picture)
    {
        zm_min = InputData[AI]->zm_min;
        zm_max = InputData[AI]->zm_max;

        rm_min = InputData[AI]->rm_min;
        rm_max = InputData[AI]->rm_max;
    }

    InputData[AI]->zm_min_disp = zm_min;
    InputData[AI]->zm_max_disp = zm_max;

    InputData[AI]->rm_min_disp = rm_min;
    InputData[AI]->rm_max_disp = rm_max;

    //  z and r ranges of mash and the max. of them

    z_range = zm_max - zm_min;
    r_range = rm_max - rm_min;



    double gra_length, rh;

    gra_length = 0.8*(double)width;

    rh = gra_length/z_range*r_range;

    if(InputData[AI]->Zoom1_H == InputData[AI]->Zoom1_V)
    {
      if(rh <= (double)height)
        mesh_gra.length = mesh_gra.length_y = 0.8*(double)width;
      else
        mesh_gra.length = mesh_gra.length_y = 0.8*(double)height;
    }
    else
    {
          mesh_gra.length   = 0.8*(double)width;
          mesh_gra.length_y = 0.8*(double)height;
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
void Set_Mesh_Graph(int width, int height)
{
    int    kmax, n;
    double zm_min, zm_max, rm_min, rm_max;
    double z_range, r_range, mesh_scale, mesh_scale_r, z_centre, r_centre;

    kmax = InputData[AI]->mesh.j1*InputData[AI]->mesh.i1;


    zm_min = InputData[AI]->node[1].z;
    zm_max = InputData[AI]->node[kmax].z;
    rm_min = 0;
    rm_max = InputData[AI]->node[1].r;

    if(InputData[AI]->Reset_Mesh_Picture)
    {
        zm_min = InputData[AI]->zm_min;
        zm_max = InputData[AI]->zm_max;

        rm_min = InputData[AI]->rm_min;
        rm_max = InputData[AI]->rm_max;
    }

    InputData[AI]->zm_min_disp = zm_min;
    InputData[AI]->zm_max_disp = zm_max;

    InputData[AI]->rm_min_disp = rm_min;
    InputData[AI]->rm_max_disp = rm_max;


    //  z and r ranges of mash and the max. of them

    z_range = zm_max - zm_min;
    r_range = rm_max - rm_min;

    //  set mesh scale

    if(InputData[AI]->Zoom1_H == InputData[AI]->Zoom1_V)
//    if(InputData[AI]->Zoom1_H == 1.0 && InputData[AI]->Zoom1_V == 1.0)
    {
        mesh_gra.zr_max = (z_range > r_range) ? z_range : r_range;

        mesh_scale = mesh_scale_r = mesh_gra.length /mesh_gra.zr_max;
    }
    else
    {
        mesh_gra.z_max = z_range;
        mesh_gra.r_max = r_range;

        mesh_scale   = mesh_gra.length /z_range;
        mesh_scale_r = mesh_gra.length_y /r_range;
    }

    z_centre = zm_min + 0.5*z_range;
    r_centre = rm_min + 0.5*r_range;

    for(n=1; n <= kmax; ++n)
    {
        mesh_gra.z[n] = 0.5*(double)width +(InputData[AI]->node[n].z-z_centre)*mesh_scale;
        mesh_gra.r[n] = 0.5*(double)height-(InputData[AI]->node[n].r-r_centre)*mesh_scale_r;
    }


    if(InputData[AI]->Reset_Mesh_Picture)
    {
        InputData[AI]->zl = 0.5*(double)width  + (zm_min - z_centre)*mesh_scale;
        InputData[AI]->zr = 0.5*(double)width  + (zm_max - z_centre)*mesh_scale;

        InputData[AI]->rb = 0.5*(double)height - (rm_min - r_centre)*mesh_scale_r;
        InputData[AI]->rt = 0.5*(double)height - (rm_max - r_centre)*mesh_scale_r;
    }
}
//---------------------------------------------------------------------------
void Plot_Mesh_Graph(TCanvas *pCanvas, int FS)
{
    int  i, j, ip, jp, n, nstart, nend;
    int n_left, n_right, n_up, n_down;

    GUIPen(pCanvas, clFuchsia, 1, FS);

    //  plot z lines

    jp = 1;
    for(j=1; j <= InputData[AI]->mesh.j1; ++j)
    {
        nstart = (j-1)*InputData[AI]->mesh.i1 + 1;
        nend   = j*    InputData[AI]->mesh.i1;

        if(InputData[AI]->mesh.type == "coarse")
        {
            if(j != InputData[AI]->mesh.ja[jp]) continue;
            else ++jp;
        }

        Plot_Grid_Line(pCanvas, mesh_gra.z, mesh_gra.r, nstart, nend, 1, FS);
    }

    //  plot r lines

    ip = 1;
    for(i=1; i <= InputData[AI]->mesh.i1; ++i)
    {
        nstart = i;
        nend   = i + (InputData[AI]->mesh.j1-1) * InputData[AI]->mesh.i1;

        if(InputData[AI]->mesh.type == "coarse")
        {
            if(i != InputData[AI]->mesh.ia[ip]) continue;
            else ++ip;
        }

        Plot_Grid_Line(pCanvas, mesh_gra.z, mesh_gra.r, nstart, nend, InputData[AI]->mesh.i1, FS);
    }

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


    GUIPen(pCanvas, clBlue, 3, FS);

    if(InputData[AI]->Reset_Mesh_Picture == 1)
    {
     GUIMove(pCanvas, InputData[AI]->zl, InputData[AI]->rb, FS);
     GUIDraw(pCanvas, InputData[AI]->zl, InputData[AI]->rt, FS);
     GUIDraw(pCanvas, InputData[AI]->zr, InputData[AI]->rt, FS);
     GUIDraw(pCanvas, InputData[AI]->zr, InputData[AI]->rb, FS);
     GUIDraw(pCanvas, InputData[AI]->zl, InputData[AI]->rb, FS);
    }

//------------------------------------------------------------------------------
    //  check if mesh lines cross with each other

    //  check z & r lines
    for(j=1; j <= InputData[AI]->mesh.j1-1; ++j)
    for(i=1; i <= InputData[AI]->mesh.i1; ++i)
    {
        n_left    = (j-1)*InputData[AI]->mesh.i1 + i;
        n_right   = n_left + InputData[AI]->mesh.i1;

        if(InputData[AI]->node[n_left].z >=InputData[AI]->node[n_right].z)
                throw Exception(": Mesh lines cross each other in z direction");
    }

    //  check z & r lines
    for(j=1; j <= InputData[AI]->mesh.j1; ++j)
    for(i=1; i <= InputData[AI]->mesh.i1-1; ++i)
    {
        n_left    = (j-1)*InputData[AI]->mesh.i1 + i;
        n_down    = n_left + 1;

        if(InputData[AI]->node[n_left].r <= InputData[AI]->node[n_down].r)
                throw Exception(": Mesh lines cross each other in r direction");
    }
//------------------------------------------------------------------------------
}
//---------------------------------------------------------------------------
void Plot_Component
    (TCanvas *pCanvas, int ia, int ib, int ja, int jb, TColor cl, int FS)
{
    int  n, node1, node2, node3, node4;

    GUIPen(pCanvas, cl, 2, FS);

    node1 = (ja-1)*InputData[AI]->mesh.i1 + ia;
    node2 = (ja-1)*InputData[AI]->mesh.i1 + ib;
    node3 = (jb-1)*InputData[AI]->mesh.i1 + ia;
    node4 = (jb-1)*InputData[AI]->mesh.i1 + ib;

    Plot_Grid_Line(pCanvas, mesh_gra.z, mesh_gra.r, node1, node2, 1, FS);
    Plot_Grid_Line(pCanvas, mesh_gra.z, mesh_gra.r, node3, node4, 1, FS);
    Plot_Grid_Line(pCanvas, mesh_gra.z, mesh_gra.r, node1, node3, InputData[AI]->mesh.i1, FS);
    Plot_Grid_Line(pCanvas, mesh_gra.z, mesh_gra.r, node2, node4, InputData[AI]->mesh.i1, FS);
}
//---------------------------------------------------------------------------
void Plot_Grid_Line(TCanvas *pCanvas, double x[], double y[],
                    int n1, int n2, int nstep, int FS)
{
  int n;

  GUIMove(pCanvas, x[n1], y[n1], FS);

  for (n=n1; n <= n2; n += nstep) GUIDraw(pCanvas, x[n], y[n], FS);
}
//---------------------------------------------------------------------------
void Draw_Mesh_Scale_Bar(TCanvas *pCanvas, int width, int height,
                         double Zoom1_H, double Zoom1_V, int FS)
{
    static double m_scale, m_scale_r;
    String g_scale;

    //  initialize xb_scale, xm_scale, xs_scale, xt_scale, sp_scale,


    if(Zoom1_H == Zoom1_V)
        m_scale = mesh_gra.zr_max;
    else
    {
      if(Zoom1_H > Zoom1_V)
        m_scale   = mesh_gra.z_max;
      else
        m_scale_r = mesh_gra.r_max;
    }

    int x1 = (int)((double)width/2.0 - mesh_gra.length/2.0);

    GUIPen(pCanvas, clBlack, 1, FS);

    double dx = (double)width/63.0;
    int idx = (int)dx;

    double dy = (double)height/30.0;
    if(FS) dy *=-1.0;
    int idy = (int)dy;

    int ibar = abs(idy);


    GUIMove(pCanvas, x1,                 height-idy, FS);
    GUIDraw(pCanvas, x1+mesh_gra.length, height-idy, FS);
    GUIMove(pCanvas, x1,                 height-idy, FS);
    GUIDraw(pCanvas, x1,                 height-idy-ibar, FS);
    GUIMove(pCanvas, x1+mesh_gra.length, height-idy, FS);
    GUIDraw(pCanvas, x1+mesh_gra.length, height-idy-ibar, FS);


    GUIFont(pCanvas, clBlack, 8, "Courier New", FS);

    if(Zoom1_H == Zoom1_V)
        g_scale = "Mesh Scale: " + String(m_scale*1.e3) + " (mm)";
    else
        g_scale = "z Scale: " + String(m_scale*1.e3) + " (mm)";

    int text_y = height-3*idy;

    if(FS) text_y = height;

    GUIWrite(pCanvas, x1+0.3*mesh_gra.length, text_y, g_scale, FS);

    if(Zoom1_H != Zoom1_V)
    {
        int y1 = (int)((double)height/2.0 - mesh_gra.length_y/2.0);

        GUIPen(pCanvas, clBlack, 1, FS);
        GUIMove(pCanvas, idx, y1                  , FS);
        GUIDraw(pCanvas, idx, y1+mesh_gra.length_y, FS);
        GUIMove(pCanvas, idx, y1                  , FS);
        GUIDraw(pCanvas, idx, y1                  , FS);
        GUIMove(pCanvas, idx, y1+mesh_gra.length_y, FS);
        GUIDraw(pCanvas, idx, y1+mesh_gra.length_y, FS);

        g_scale = "r Scale: " + String(m_scale_r*1.e3) + " (mm)";

        LOGFONT lf; // Windows native font structure

        pCanvas->Brush->Style = bsClear; // set the brush style to transparent
        ZeroMemory(&lf, sizeof(LOGFONT));

        lf.lfHeight = 13;
        lf.lfEscapement = 10 * 270; // degrees to rotate
        lf.lfOrientation = 10 * 270;
        lf.lfCharSet = DEFAULT_CHARSET;
        strcpy(lf.lfFaceName, "Courier New");

        pCanvas->Font->Handle = CreateFontIndirect(&lf);

        pCanvas->TextOut(30, y1+0.3*mesh_gra.length_y, g_scale); // output the rotated font
    }

}
//---------------------------------------------------------------------------
void Plot_EquiPot_Lines(TImage* Image1, int kc, int FS)
{
    int     width, height, n, nmax, num_lines;
    double  *pot_ini, *pot_fin, *pot_step;
    String  title, caption = "Equi-potential Lines -";

    AI = OpticsAber->FindIndexOfActiveFile();

    Set_EP_Lines_Parameters (&num_lines);

    //  set and draw plot box

    TCanvas *pCanvas = Image1->Canvas;

    width = Image1->Width;
    height= Image1->Height;

    TRect NewRect = Rect(0, 0, width, height);
    if(kc == 1)
        pCanvas->Brush->Color = clWhite;
    else
        pCanvas->Brush->Color = clBtnFace;

    pCanvas->FillRect(NewRect);

    Set_EP_Plot_Box(Image1, box, FS);
    Draw_Plot_Box(pCanvas,  box[0], 0, FS);

    //  set and plot component

    nmax = InputData[AI]->mesh.j1*InputData[AI]->mesh.i1;

    mesh_gra.z = new double[nmax+1];
    mesh_gra.r = new double[nmax+1];

    Set_EP_Graph(width, height);
    Plot_Component_Graph(pCanvas, 1, FS);

    for(n=1; n <= nmax; ++n) InputData[AI]->node[n].r *= -1.0;

    Set_EP_Graph(width, height);
    Plot_Component_Graph(pCanvas, 1, FS);

    for(n=1; n <= nmax; ++n) InputData[AI]->node[n].r *= -1.0;

    //  plot equi-potential lines

    Plot_EquiPotential_lines(pCanvas, num_lines, width, height, FS);


    if(InputData[AI]->mesh.symmetry)
    {
        for(n=1; n <= nmax; ++n) InputData[AI]->node[n].z *= -1.0;

        Set_EP_Graph(width, height);
        Plot_Component_Graph(pCanvas, 1, FS);

        for(n=1; n <= nmax; ++n) InputData[AI]->node[n].r *= -1.0;

        Set_EP_Graph(width, height);
        Plot_Component_Graph(pCanvas, 1, FS);

        for(n=1; n <= nmax; ++n) InputData[AI]->node[n].r *= -1.0;

        //  plot equi-potential lines

        Plot_EquiPotential_lines(pCanvas, num_lines, width, height, FS);
    }

    Write_Box_Title(pCanvas, width, 4, title, FS);
    Draw_Mesh_Scale_Bar(pCanvas, width, height,
                        InputData[AI]->Zoom2_H,  InputData[AI]->Zoom2_V, FS);

//    EquiPotPlot[AI]->BringToFront();

//    Close();
//    if(ElensDefForm != NULL) ElensDefForm->Close();

//    InputData[AI]->FEMField_Done = 0;

//    Free_Mesh_Memory();
//    Free_FieldCOM_Memory ();
    Free_AberGRA_Memory ();

    Image1->Visible = true;
    Image1->Enabled = true;
    Image1->Transparent = false;
}
//---------------------------------------------------------------------------
void Plot_Column_Configuration(TImage* Image1, String caption,
                               int ID, int kc, int FS)
{
    int width, height, i, jp;
    double column_rmax, z_scale, r_scale, zc, sf;
    String title, fname;

    AI = OpticsAber->FindIndexOfActiveFile();

    column_rmax = Set_Max_Column_Radius();

    TCanvas *pCanvas = Image1->Canvas;

    width = Image1->Width;
    height= Image1->Height;

    TRect NewRect = Rect(0, 0, width, height);
    pCanvas->Brush->Color = clWhite;
    pCanvas->FillRect(NewRect);

    Set_Plot_Box(Image1, box, ID, FS);
    Draw_Plot_Box (pCanvas,  box[0], 0, FS);
    Draw_Plot_Box (pCanvas,  box[1], 1, FS);

    Set_Column_Scale(box[1], column_rmax, &z_scale, &r_scale);

    Draw_Inter_Image_And_Aperture_Plane
    (pCanvas, box[1], column_rmax, z_scale, r_scale, "column", FS);

    //  use same scale for r and z direction
    r_scale = z_scale;

    Write_Column_Text(pCanvas, box[1], -column_rmax, column_rmax, FS);
    Write_Box_Title(pCanvas, width, 4, title, FS);

    if(InputData[AI]->column.nleb > 0)
        for(i=1; i <= InputData[AI]->column.nleb; ++i)
        {
            fname = InputData[AI]->mlens[i].Get_FileName();
            zc    = InputData[AI]->mlens[i].Get_zlb();
            sf    = InputData[AI]->mlens[i].Get_scalb();

            Plot_Each_Optical_Element
            (pCanvas, box[1], fname, zc, sf, z_scale, r_scale, "ML", i, FS);
        }

    if(InputData[AI]->column.nlev > 0)
        for(i=1; i <= InputData[AI]->column.nlev; ++i)
        {
            fname = InputData[AI]->elens[i].Get_FileName();
            zc    = InputData[AI]->elens[i].Get_zlv();
            sf    = InputData[AI]->elens[i].Get_scalv();

            Plot_Each_Optical_Element
            (pCanvas, box[1], fname, zc, sf, z_scale, r_scale, "EL", i, FS);
        }

    if(InputData[AI]->column.ndem > 0)
        for(i=1; i <= InputData[AI]->column.ndem; ++i)
        {
            fname = InputData[AI]->maindef[i].Get_FileName();
            zc    = InputData[AI]->maindef[i].Get_zdef();
            sf    = InputData[AI]->maindef[i].Get_scadef();

            pCanvas->Pen->Color = clAqua;
            Plot_Each_Optical_Element
            (pCanvas, box[1], fname, zc, sf, z_scale, r_scale, "MD", i, FS);
        }

    if(InputData[AI]->column.ndes > 0)
        for(i=1; i <= InputData[AI]->column.ndes; ++i)
        {
            fname = InputData[AI]->subdef[i].Get_FileName();
            zc    = InputData[AI]->subdef[i].Get_zdef();
            sf    = InputData[AI]->subdef[i].Get_scadef();

            pCanvas->Pen->Color = clLime;
            Plot_Each_Optical_Element
            (pCanvas, box[1], fname, zc, sf, z_scale, r_scale, "SD", i, FS);
        }

    if(InputData[AI]->column.ndet > 0)
        for(i=1; i <= InputData[AI]->column.ndet; ++i)
        {
            fname = InputData[AI]->tertdef[i].Get_FileName();
            zc    = InputData[AI]->tertdef[i].Get_zdef();
            sf    = InputData[AI]->tertdef[i].Get_scadef();

            GUIPen(pCanvas, clBlue, 1, FS);
            Plot_Each_Optical_Element
            (pCanvas, box[1], fname, zc, sf, z_scale, r_scale, "TD", i, FS);
        }

    Image1->Visible = true;
    Image1->Enabled = true;
    Image1->Transparent = false;
}
//---------------------------------------------------------------------------
void Plot_Each_Optical_Element
    (TCanvas *pCanvas, const PlotBox& box, String fname,
    double zc, double sf, double z_scale, double r_scale, String spec_ID,
    int i, int FS)
{
    int    dot_pos, n, nmax, num_coil, num_ele, z_spec, r_spec;
    String FileName, input_type, spec;
    FILE *msh_file;

    dot_pos = fname.Pos('.');
    FileName = fname.Delete(dot_pos+1, 3) + "dat";

    if(InputData[AI]->DirName.Length() == 3)
      FileName = InputData[AI]->DirName + FileName.LowerCase();
    else
      FileName = InputData[AI]->DirName + "\\" + FileName.LowerCase();

    msh_file = fopen(FileName.c_str(), "r");

    if(msh_file == NULL)
        Plot_Element_Graph(pCanvas, box, zc, z_scale, r_scale, spec_ID, i, FS);
    else
    {
      OpticsAber->RichEditSel->Clear();
      OpticsAber->RichEditSel->Lines->LoadFromFile(FileName);

      OpticsAber->Find_Input_File_Type(OpticsAber->RichEditSel);

      input_type = OpticsAber->InputType;


      for(int k=0; k <= OpticsAber->RichEditSel->Lines->Count; ++k)
       InputData[AI]->mesh.data_line[k] = Trim(OpticsAber->RichEditSel->Lines->Strings[k]).c_str();

      InputData[AI]->mesh.data_line_count = OpticsAber->RichEditSel->Lines->Count;

      if(input_type == "FEM")
      {
        Initialize_AberGRA_Memory ();
        Set_FEM_Mesh();

        //  set and plot component

        nmax = InputData[AI]->mesh.j1*InputData[AI]->mesh.i1;

        mesh_gra.z = new double[nmax+1];
        mesh_gra.r = new double[nmax+1];

        Set_Column_Graph(zc, sf, box, z_scale, r_scale);
        Plot_Component_Graph(pCanvas, 0, FS);

        for(n=1; n <= nmax; ++n) InputData[AI]->node[n].r *= -1.0;

        Set_Column_Graph(zc, sf, box, z_scale, r_scale);
        Plot_Component_Graph(pCanvas, 0, FS);

        for(n=1; n <= nmax; ++n) InputData[AI]->node[n].r *= -1.0;

        if(InputData[AI]->mesh.symmetry)
        {
            for(n=1; n <= nmax; ++n) InputData[AI]->node[n].z *= -1.0;

            Set_Column_Graph(zc, sf, box, z_scale, r_scale);
            Plot_Component_Graph(pCanvas, 0, FS);

            for(n=1; n <= nmax; ++n) InputData[AI]->node[n].r *= -1.0;

            Set_Column_Graph(zc, sf, box, z_scale, r_scale);
            Plot_Component_Graph(pCanvas, 0, FS);
        }

        z_spec = (int)(box.xl+(zc-InputData[AI]->focus.zoa)*z_scale);
        r_spec = (int)(0.5*(box.yb+box.yt) - InputData[AI]->node[1].r*r_scale)-15;
        spec   = spec_ID+IntToStr(i);

        GUIFont(pCanvas, 7, "Courier New", FS);
        GUIWrite(pCanvas, z_spec, r_spec, spec.c_str(), FS);

//        Free_Mesh_Memory();
//        Free_FieldCOM_Memory ();
        Free_AberGRA_Memory ();
      }
      else if(input_type == "BIO")
      {
        Read_BIO_data(&num_coil);

        Plot_Magnetic_Deflector(pCanvas, box, zc, sf, z_scale, r_scale, num_coil, FS);

        z_spec = (int)(box.xl+(zc-InputData[AI]->focus.zoa)*z_scale);
        r_spec = (int)(0.5*(box.yb+box.yt) - InputData[AI]->coil[1].r2*r_scale)-15;
        spec   = spec_ID+IntToStr(i);
        GUIWrite(pCanvas, z_spec, r_spec, spec.c_str(), FS);
      }
      else if(input_type == "CDM")
      {
        Read_DeflElectrode_data(&num_ele);

        Plot_Electrostatic_Deflector(pCanvas, box, zc, sf, z_scale, r_scale, num_ele, FS);
        if(InputData[AI]->coor.symmetry)
        {
            for(n=1; n <= num_ele; ++n)
            {
                InputData[AI]->electrode[n].z1 *= -1.0;
                InputData[AI]->electrode[n].z2 *= -1.0;
            }

            Plot_Electrostatic_Deflector(pCanvas, box, zc, sf, z_scale, r_scale, num_ele, FS);
        }

        z_spec = (int)(box.xl+(zc-InputData[AI]->focus.zoa)*z_scale);
        r_spec = (int)(0.5*(box.yb+box.yt) - InputData[AI]->electrode[1].r2*r_scale)-15;
        spec   = spec_ID+IntToStr(i);
        GUIWrite(pCanvas, z_spec, r_spec, spec.c_str(), FS);
      }
      else
      {
        fclose(msh_file);
        throw Exception(": Invalid input lens or deflector data file");
      }

      fclose(msh_file);
    }
}
//---------------------------------------------------------------------------
void Plot_Element_Graph
(TCanvas *pCanvas, const PlotBox& box, double zc, double z_scale, double r_scale,
String spec_ID, int i, int FS)
{
  int j, z_spec, r_spec;
  double a, b, dth, th;
  double graph_z[38], graph_r[38];
  String spec;

  a = (InputData[AI]->focus.zia - InputData[AI]->focus.zoa)*0.025;
  b = (InputData[AI]->focus.zia - InputData[AI]->focus.zoa)*0.1;

  if(spec_ID == "ML" || spec_ID == "EL")
  {
    dth =  10.0;
    th  = -10.0;

    for(j=1; j <= 37; ++j)
    {
     th += dth;
     graph_z[j] = box.xl + ( a*cos(th*atan(1.0)/45.0) + zc - InputData[AI]->focus.zoa)*z_scale;
     graph_r[j] = 0.5*(box.yb+box.yt) - b*sin(th*atan(1.0)/45.0)*r_scale;
    }

    GUIMove(pCanvas, graph_z[1], graph_r[1], FS);
    for(j=2; j <= 37; ++j)
        GUIDraw(pCanvas, graph_z[j], graph_r[j], FS);

    GUIDraw(pCanvas, graph_z[1], graph_r[1], FS);

    z_spec = (int)graph_z[10];
    r_spec = (int)graph_r[10]-15;
  }
  else
  {
    graph_z[1] = box.xl + (zc - InputData[AI]->focus.zoa)*z_scale;
    graph_r[1] = 0.5*(box.yb+box.yt) - 0.5*b*r_scale;

    graph_z[2] = box.xl + (-0.5*a + zc- InputData[AI]->focus.zoa)*z_scale;
    graph_r[2] = 0.5*(box.yb+box.yt) + 0.5*b*r_scale;

    graph_z[3] = box.xl + ( 0.5*a + zc- InputData[AI]->focus.zoa)*z_scale;
    graph_r[3] = graph_r[2];

    graph_z[4] = graph_z[1];
    graph_r[4] = graph_r[1];

    GUIMove(pCanvas, graph_z[1], graph_r[1], FS);
    for(j=2; j <= 4; ++j)
        GUIDraw(pCanvas, graph_z[j], graph_r[j], FS);
  }

  spec   = spec_ID+IntToStr(i);
  GUIWrite(pCanvas, z_spec, r_spec, spec.c_str(), FS);
}
//---------------------------------------------------------------------------
void Set_Column_Scale
    (const PlotBox& box, double column_rmax, double *z_scale, double *r_scale)
{
    //  set x and y scales

    *z_scale = (box.xr-box.xl)/(InputData[AI]->focus.zia - InputData[AI]->focus.zoa);
    *r_scale = (box.yb-box.yt)/(2.0*column_rmax);
}
//---------------------------------------------------------------------------
double Set_Max_Column_Radius()
{
    int i, dot_pos;
    String fname;
    FILE* msh_file;
    double column_rmax, scale;

    column_rmax = 0.0;

    if(InputData[AI]->column.nleb > 0)
        for(i=1; i <= InputData[AI]->column.nleb; ++i)
        {
            fname = InputData[AI]->mlens[i].Get_FileName();
            dot_pos = fname.Pos('.');
            fname = fname.Delete(dot_pos+1, 3) + "dat";

            if(InputData[AI]->DirName.Length() == 3)
                fname = InputData[AI]->DirName + fname.LowerCase();
            else
                fname = InputData[AI]->DirName + "\\" + fname.LowerCase();

            scale = InputData[AI]->mlens[i].Get_scalb();

            msh_file = fopen(fname.c_str(), "r");

            if(msh_file == NULL) continue;
//                throw Exception(": Can't open file: " + fname);

            Get_Rmax(msh_file, scale, &column_rmax);
            fclose (msh_file);
        }

    if(InputData[AI]->column.nlev > 0)
        for(i=1; i <= InputData[AI]->column.nlev; ++i)
        {
            fname = InputData[AI]->elens[i].Get_FileName();
            dot_pos = fname.Pos('.');
            fname = fname.Delete(dot_pos+1, 3) + "dat";

            if(InputData[AI]->DirName.Length() == 3)
                fname = InputData[AI]->DirName + fname.LowerCase();
            else
                fname = InputData[AI]->DirName + "\\" + fname.LowerCase();

            scale = InputData[AI]->elens[i].Get_scalv();

            msh_file = fopen(fname.c_str(), "r");

            if(msh_file == NULL) continue;
//                throw Exception(": Can't open file: " + fname);

            Get_Rmax(msh_file, scale, &column_rmax);
            fclose (msh_file);
        }

    if(column_rmax == 0.0) column_rmax = 0.5*(InputData[AI]->focus.zia - InputData[AI]->focus.zoa);

    return column_rmax;
}
//---------------------------------------------------------------------------
void Get_Rmax(FILE* msh_file, double scale, double* column_rmax)
{
    int   blines;
    char  buff[451];
    String line, InDataS[251], buff_str;

    blines = 0;
    while(fgets (buff, 450, msh_file) != NULL)
    {
        buff_str = buff;
        line = Trim(buff_str);
        if(line.Length() == 0) ++blines;
        if(blines == 2) break;
    }

    fgets(buff, 450, msh_file);

    fgets(buff, 450, msh_file);
    buff_str = buff;
    line = Trim(buff_str);
    Set_Substrings(line, InDataS);

    if(scale*InDataS[2].ToDouble()*1.0e-3 > *column_rmax)
        *column_rmax = scale*InDataS[2].ToDouble()*1.0e-3;
}
//---------------------------------------------------------------------------
void Set_Column_Graph(double zc, double sf, const PlotBox& box, double z_scale, double r_scale)
{
    int kmax, n;;

    kmax = InputData[AI]->mesh.j1*InputData[AI]->mesh.i1;

    for(n=1; n <= kmax; ++n)
    {
        mesh_gra.z[n] = box.xl+((InputData[AI]->node[n].z*sf+zc)-InputData[AI]->focus.zoa)*z_scale;
        mesh_gra.r[n] = 0.5*(box.yb+box.yt) - InputData[AI]->node[n].r*sf*r_scale;
    }
}
//---------------------------------------------------------------------------
void Plot_Magnetic_Deflector(TCanvas *pCanvas, const PlotBox& box,
    double zc, double sf, double z_scale, double r_scale, int num_coil, int FS)
{
    int n;
    double z_left, z_right, r_bottom, r_top;

    // Plot magnetic deflector defined by Bio-Savart Law

    for(n=1; n <= num_coil; ++n)
    {
        z_left    = box.xl+((-0.5*InputData[AI]->coil[n].length*sf-InputData[AI]->coor.zc+zc)-InputData[AI]->focus.zoa)*z_scale;
        r_top     = 0.5*(box.yb+box.yt) - InputData[AI]->coil[n].r2*sf*r_scale;
        z_right   = box.xl+(( 0.5*InputData[AI]->coil[n].length*sf-InputData[AI]->coor.zc+zc)-InputData[AI]->focus.zoa)*z_scale;
        r_bottom  = 0.5*(box.yb+box.yt) - InputData[AI]->coil[n].r1*sf*r_scale;

        Plot_Deflector_Coil(pCanvas, z_left, z_right, r_top, r_bottom, FS);
    }

    for(n=1; n <= num_coil; ++n)
    {
        InputData[AI]->coil[n].r1 *= -1.0;
        InputData[AI]->coil[n].r2 *= -1.0;
        z_left    = box.xl+((-0.5*InputData[AI]->coil[n].length*sf-InputData[AI]->coor.zc+zc)-InputData[AI]->focus.zoa)*z_scale;
        r_top     = 0.5*(box.yb+box.yt) - InputData[AI]->coil[n].r2*sf*r_scale;
        z_right   = box.xl+(( 0.5*InputData[AI]->coil[n].length*sf-InputData[AI]->coor.zc+zc)-InputData[AI]->focus.zoa)*z_scale;
        r_bottom  = 0.5*(box.yb+box.yt) - InputData[AI]->coil[n].r1*sf*r_scale;

        Plot_Deflector_Coil(pCanvas, z_left, z_right, r_top, r_bottom, FS);


        //  reset r1 and r2 back to original ones

        InputData[AI]->coil[n].r1 *= -1.0;
        InputData[AI]->coil[n].r2 *= -1.0;
    }
}
//---------------------------------------------------------------------------
void Plot_Deflector_Coil
(TCanvas* pCanvas, double z_left, double z_right, double r_top, double r_bottom, int FS)
{
    GUIMove(pCanvas, z_left,  r_top, FS);
    GUIDraw(pCanvas, z_right, r_top, FS);
    GUIDraw(pCanvas, z_right, r_bottom, FS);
    GUIDraw(pCanvas, z_left,  r_bottom, FS);
    GUIDraw(pCanvas, z_left,  r_top, FS);
    GUIDraw(pCanvas, z_right, r_bottom, FS);

    GUIMove(pCanvas, z_left,  r_bottom, FS);
    GUIDraw(pCanvas, z_right, r_top, FS);
}
//---------------------------------------------------------------------------
void Plot_Electrostatic_Deflector(TCanvas *pCanvas, const PlotBox& box,
    double zc, double sf, double z_scale, double r_scale, int num_ele, int FS)
{
    int n;
    double z_left, z_right, r_left, r_right;

    // Plot electrostatic deflector defined by CDM

    for(n=1; n <= num_ele; ++n)
    {
        z_left    = box.xl+((InputData[AI]->electrode[n].z1*sf-InputData[AI]->coor.zc+zc)-InputData[AI]->focus.zoa)*z_scale;
        r_left    = 0.5*(box.yb+box.yt) - InputData[AI]->electrode[n].r1*sf*r_scale;
        z_right   = box.xl+((InputData[AI]->electrode[n].z2*sf-InputData[AI]->coor.zc+zc)-InputData[AI]->focus.zoa)*z_scale;
        r_right   = 0.5*(box.yb+box.yt) - InputData[AI]->electrode[n].r2*sf*r_scale;

        Plot_Deflector_Electrode(pCanvas, z_left, z_right, r_left, r_right, FS);
    }

    for(n=1; n <= num_ele; ++n)
    {
        InputData[AI]->electrode[n].r1 *= -1.0;
        InputData[AI]->electrode[n].r2 *= -1.0;
        z_left    = box.xl+((InputData[AI]->electrode[n].z1*sf-InputData[AI]->coor.zc+zc)-InputData[AI]->focus.zoa)*z_scale;
        r_left    = 0.5*(box.yb+box.yt) - InputData[AI]->electrode[n].r1*sf*r_scale;
        z_right   = box.xl+((InputData[AI]->electrode[n].z2*sf-InputData[AI]->coor.zc+zc)-InputData[AI]->focus.zoa)*z_scale;
        r_right   = 0.5*(box.yb+box.yt) - InputData[AI]->electrode[n].r2*sf*r_scale;

        Plot_Deflector_Electrode(pCanvas, z_left, z_right, r_left, r_right, FS);

        //  reset r1 and r2 back to original ones

        InputData[AI]->electrode[n].r1 *= -1.0;
        InputData[AI]->electrode[n].r2 *= -1.0;
    }

}
//---------------------------------------------------------------------------
void Plot_Deflector_Electrode
(TCanvas* pCanvas, double z_left, double z_right, double r_left, double r_right, int FS)
{
    GUIMove(pCanvas, z_left,  r_left, FS);
    GUIDraw(pCanvas, z_right, r_right, FS);
}
//---------------------------------------------------------------------------
void Write_Column_Text
    (TCanvas *pCanvas, const PlotBox &box, double r_min, double r_max, int FS)
{
    char c_min[30], c_max[30];
    int  xt, yt, xc_min, xc_max, yc_min, yc_max;

    //  write z min and max

    sprintf(c_min, "%8.2lf", InputData[AI]->focus.zoa*1.e3);
    sprintf(c_max, "%8.2lf", InputData[AI]->focus.zia*1.e3);

    xt     = (int)( 0.5*(box.xl+box.xr) );
    yt     = box.yb+2;
    xc_min = box.xl-30;
    xc_max = box.xr-30;

    GUIFont(pCanvas, clBlack, 7, "Courier New", FS);

    GUIWrite(pCanvas, xc_min, yt, c_min, FS);
    GUIWrite(pCanvas, xc_max, yt, c_max, FS);
    GUIWrite(pCanvas, xt, yt, "z(mm)", FS);

    //  write f min and max

//------------------------------------------------------------------------------
    //  use same scale for r and z direction
//    sprintf(c_min, "%8.2f", r_min*1.0e3);
//    sprintf(c_max, "%8.2f", r_max*1.0e3);

    double w, h, rb, rt;

    w = (double)(box.xr - box.xl);
    h = (double)(box.yb - box.yt);

    rb = -0.5*(InputData[AI]->focus.zia-InputData[AI]->focus.zoa)*h/w;
    rt = -rb;

    sprintf(c_min, "%8.2f", rb*1.0e3);
    sprintf(c_max, "%8.2f", rt*1.0e3);
//------------------------------------------------------------------------------

    int xos1 = (box.xr - box.xl)/9;

    xt     = box.xl - xos1;
    if(xt <0) xt = 0;
    yt     = (int)( 0.5*(box.yb+box.yt) ) - 4;
    yc_min = box.yb-8;
    yc_max = box.yt-4;

    GUIWrite(pCanvas, xt, yc_max, c_max, FS);
    GUIWrite(pCanvas, xt, yc_min, c_min, FS);
    GUIWrite(pCanvas, xt, yt, "r(mm)", FS);
}
//---------------------------------------------------------------------------
void Initialize_AberGRA_Memory ()
{
    mesh_gra.z = 0;
    mesh_gra.r = 0;
}
//---------------------------------------------------------------------------
void Free_AberGRA_Memory ()
{
    if(mesh_gra.z != NULL) delete[] mesh_gra.z;
    if(mesh_gra.r != NULL) delete[] mesh_gra.r;
}
//---------------------------------------------------------------------------
void Plot_BIO_Deflector(TImage* Image1, int kc, int FS)
{
    int     i, width, height, num_coil;
    double  z_range, r_range;
    String  title, caption = "Magnetic Deflector -";

    AI = OpticsAber->FindIndexOfActiveFile();
    if(AI > 0) OpticsAber->Find_Input_File_Type(InputData[AI]->RichEdit1);

    Read_BIO_data(&num_coil);

    TCanvas *pCanvas = Image1->Canvas;

    //  set and draw plot box

    width = Image1->Width;
    height= Image1->Height;

    TRect NewRect = Rect(0, 0, width, height);
    pCanvas->Brush->Color = clWhite;
    pCanvas->FillRect(NewRect);

    Set_BIO_Plot_Box(Image1, box, num_coil, &z_range, &r_range, FS);
    Draw_Plot_Box(pCanvas,  box[0], 0, FS);

    if(num_coil == 1)
      Set_Single_BIO_Graph(pCanvas, width, height, z_range, r_range, 1, FS);
    else
     for(i=1; i <= num_coil; ++i)
      Set_BIO_Graph(pCanvas, width, height, z_range, r_range, i, FS);

    Image1->Visible = true;
    Image1->Enabled = true;
    Image1->Transparent = false;
}
//---------------------------------------------------------------------------
void Set_BIO_Plot_Box(TImage* Image1, PlotBox box[], int num_coil,
                      double* z_range, double* r_range, int FS)
{
    int i, width, height;

    //  set box for plot

    width  = Image1->Width;
    height = Image1->Height;

    box[0].xl = 0.0;
    box[0].yt = 0.0;
    box[0].xr = (double)width -2.0;
    box[0].yb = (double)height-2.0;

    //  z and r ranges of mash and the max. of them

    *z_range = InputData[AI]->coil[1].length;
    *r_range = InputData[AI]->coil[1].r2;
    for(i=2; i <= num_coil; ++i)
    {
     if(*z_range < InputData[AI]->coil[i].length) *z_range = InputData[AI]->coil[i].length;
     if(*z_range < InputData[AI]->coil[i].r2)     *r_range = InputData[AI]->coil[i].r2;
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

    if(*z_range / (*r_range*2.0) > mesh_gra.aspect_ratio)
        mesh_gra.length = 0.3*width;
    else
        mesh_gra.length = 0.4*height;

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
void Set_Single_BIO_Graph(TCanvas *pCanvas, int width, int height,
                          double z_range, double r_range, int i, int FS)
{
    int    n;
    double mesh_scale;
    double x_centre, y_centre, axis_length, angle_offset, x_axis_length, y_axis_length, z_axis_length;
    double r1, r2, phi, x, y, x1, y1, x2, y2, deg_rad;
    double angle_map1, angle_map2, phi_1, phi_2, phi_3, phi_4, zl, zr;


    mesh_gra.zr_max = (z_range > 2.0*r_range) ? z_range : 2.0*r_range;
    mesh_scale = mesh_gra.length /mesh_gra.zr_max;

    //  plot cross section in (x, y)

    x_centre    = 0.25*(double)width;
    y_centre    = 0.50*(double)height;
    axis_length = 2.5*r_range*mesh_scale;

    GUIPen(pCanvas, clBlack, 1, FS);

    GUIMove(pCanvas, x_centre - 0.5*axis_length, y_centre, FS);
    GUIDraw(pCanvas, x_centre + 0.5*axis_length, y_centre, FS);

    GUIMove(pCanvas, x_centre, y_centre - 0.5*axis_length, FS);
    GUIDraw(pCanvas, x_centre, y_centre + 0.5*axis_length, FS);

    GUIFont(pCanvas, clBlack, 8, "Courier New", FS);
    GUIWrite(pCanvas, x_centre,                  y_centre - 0.6*axis_length, "y", FS);
    GUIWrite(pCanvas, x_centre+ 0.5*axis_length, y_centre,                   "x", FS);

    //  plot the outer and inner circles

    deg_rad = atan(1.0)/45.0;

    r1  = InputData[AI]->coil[i].r1*mesh_scale;
    r2  = InputData[AI]->coil[i].r2*mesh_scale;
    phi = InputData[AI]->coil[i].phi;

    Plot_Circle(pCanvas, x_centre, y_centre, r2, FS);
    Plot_Circle(pCanvas, x_centre, y_centre, r1, FS);

    //  plot coils

    GUIPen(pCanvas, clFuchsia, 2, FS);

    //  set x and y coordinates of the coil in quadrant 1

    x1 = r1*cos(phi*deg_rad);
    y1 = r1*sin(phi*deg_rad);
    x2 = r2*cos(phi*deg_rad);
    y2 = r2*sin(phi*deg_rad);

    //  plot four coils for toroidal coils

    GUIMove(pCanvas, x_centre+x1, y_centre-y1, FS);
    GUIDraw(pCanvas, x_centre+x2, y_centre-y2, FS);

    GUIMove(pCanvas, x_centre-x1, y_centre-y1, FS);
    GUIDraw(pCanvas, x_centre-x2, y_centre-y2, FS);

    GUIMove(pCanvas, x_centre+x1, y_centre+y1, FS);
    GUIDraw(pCanvas, x_centre+x2, y_centre+y2, FS);

    GUIMove(pCanvas, x_centre-x1, y_centre+y1, FS);
    GUIDraw(pCanvas, x_centre-x2, y_centre+y2, FS);

    if(InputData[AI]->coil[i].type == "saddle")
    {
      Plot_Saddle_Section(pCanvas, x_centre, y_centre, r2, phi, 1, FS);
      Plot_Saddle_Section(pCanvas, x_centre, y_centre, r2, phi, 2, FS);
    }


    //  plot 3D structure in (r, z)

    angle_offset  = 15.0;   // degree

    x_centre      = 0.70*(double)width;
    y_centre      = 0.50*(double)height;

    x_axis_length = 0.5*r_range*mesh_scale;
    y_axis_length = 2.5*r_range*mesh_scale;
    z_axis_length = 1.5*z_range*mesh_scale;

    GUIPen(pCanvas, clBlack, 2, FS);

    GUIMove(pCanvas, x_centre - 0.5*z_axis_length, y_centre, FS);
    GUIDraw(pCanvas, x_centre + 0.5*z_axis_length, y_centre, FS);

    GUIMove(pCanvas, x_centre, y_centre, FS);
    GUIDraw(pCanvas, x_centre + x_axis_length*cos(angle_offset*deg_rad), y_centre - x_axis_length*sin(angle_offset*deg_rad), FS);

    GUIMove(pCanvas, x_centre, y_centre - 0.5*y_axis_length, FS);
    GUIDraw(pCanvas, x_centre, y_centre + 0.5*y_axis_length, FS);

    GUIWrite(pCanvas, x_centre + x_axis_length*cos(angle_offset*deg_rad), y_centre - 2.5*x_axis_length*sin(angle_offset*deg_rad), "x", FS);
    GUIWrite(pCanvas, x_centre, y_centre - 0.6*y_axis_length, "y", FS);
    GUIWrite(pCanvas, x_centre + 0.52*z_axis_length, y_centre, "z", FS);


    GUIPen(pCanvas, clFuchsia, 2, FS);

    angle_map1 = 75.0/90.0;
    angle_map2 = 105.0/90.0;

    phi_1 = (15.0  +      phi *angle_map1);
    phi_2 = (90.0  +(90.0-phi)*angle_map2);
    phi_3 = (195.0 +      phi *angle_map1);
    phi_4 = (270.0 +(90.0-phi)*angle_map2);

    zl = -0.5*z_range*mesh_scale;
    zr =  0.5*z_range*mesh_scale;

    Plot_3D_Toroidal_Section(pCanvas, x_centre, y_centre, zl, zr, r1, r2,
                             angle_offset, phi_1,
                             InputData[AI]->coil[i].type, FS);
    Plot_3D_Toroidal_Section(pCanvas, x_centre, y_centre, zl, zr, r1, r2,
                             angle_offset, phi_2,
                             InputData[AI]->coil[i].type, FS);
    Plot_3D_Toroidal_Section(pCanvas, x_centre, y_centre, zl, zr, r1, r2,
                             angle_offset, phi_3,
                             InputData[AI]->coil[i].type, FS);
    Plot_3D_Toroidal_Section(pCanvas, x_centre, y_centre, zl, zr, r1, r2,
                             angle_offset, phi_4,
                             InputData[AI]->coil[i].type, FS);

    if(InputData[AI]->coil[i].type == "saddle")
    {
     Plot_3D_Saddle_Section(pCanvas, x_centre, y_centre, zl, r2,
                            angle_offset, phi_2, phi_3, FS);
     Plot_3D_Saddle_Section(pCanvas, x_centre, y_centre, zl, r2,
                            angle_offset, phi_4-360.0, phi_1, FS);

     Plot_3D_Saddle_Section(pCanvas, x_centre, y_centre, zr, r2,
                            angle_offset, phi_2, phi_3, FS);
     Plot_3D_Saddle_Section(pCanvas, x_centre, y_centre, zr, r2,
                            angle_offset, phi_4-360.0, phi_1, FS);
    }
}
//---------------------------------------------------------------------------
void Plot_Circle(TCanvas* pCanvas, double x_centre, double y_centre,
                 double r, int FS)
{
    int n;
    double theta, x, y;

    GUIMove(pCanvas, x_centre + r, y_centre, FS);
    for(n=0; n <= 360; ++n)
    {
        theta = (double)n*atan(1.0)/45.0;

        x     = x_centre + r*cos(theta);
        y     = y_centre - r*sin(theta);

        GUIDraw(pCanvas, x, y, FS);
    }
}
//---------------------------------------------------------------------------
void Plot_Saddle_Section(TCanvas* pCanvas, double x_centre, double y_centre,
                          double r2, double phi, int k, int FS)
{
    int n;
    double x1, y1, x, y, theta, deg_rad;

    deg_rad = atan(1.0)/45.0;

    x1 = r2*cos(-phi*deg_rad);
    y1 = r2*sin(-phi*deg_rad);

    if(k == 1)
     GUIMove(pCanvas, x_centre + x1, y_centre - y1, FS);
    else
     GUIMove(pCanvas, x_centre - x1, y_centre - y1, FS);

    for(n=-90; n <= 90; ++n)
       if((double)n > -phi && (double)n < phi)
       {
        theta = (double)n*deg_rad;

        x = r2*cos(theta);
        y = r2*sin(theta);

        if(k == 1)
         GUIDraw(pCanvas, x_centre + x, y_centre - y, FS);
        else
         GUIDraw(pCanvas, x_centre - x, y_centre - y, FS);
       }

    if(k == 1)
     GUIDraw(pCanvas, x_centre + x1, y_centre + y1, FS);
    else
     GUIDraw(pCanvas, x_centre - x1, y_centre + y1, FS);
}
//---------------------------------------------------------------------------
void Plot_3D_Toroidal_Section
 (TCanvas* pCanvas, double x_centre, double y_centre, double zl, double zr,
  double r1, double r2, double angle_offset, double phi_1,
  string coil_type, int FS)
{
    double x1, y1, x2, y2, x3, x4, deg_rad;

    deg_rad = atan(1.0)/45.0;

    x1 = x_centre + zl + 0.30*r1*cos(angle_offset*deg_rad)*cos(phi_1*deg_rad);
    y1 = y_centre -           r1*sin(phi_1*deg_rad);

    x2 = x_centre + zl + 0.45*r2*cos(angle_offset*deg_rad)*cos(phi_1*deg_rad);
    y2 = y_centre -           r2*sin(phi_1*deg_rad);

    x3 = x_centre + zr + 0.30*r1*cos(angle_offset*deg_rad)*cos(phi_1*deg_rad);
    x4 = x_centre + zr + 0.45*r2*cos(angle_offset*deg_rad)*cos(phi_1*deg_rad);

    if(r1 != r2)
    {
     GUIMove(pCanvas, x1, y1, FS);
     GUIDraw(pCanvas, x2, y2, FS);

     if(coil_type == "toroidal")
      GUIDraw(pCanvas, x4, y2, FS);
     else
      GUIMove(pCanvas, x4, y2, FS);

     GUIDraw(pCanvas, x3, y1, FS);
     GUIDraw(pCanvas, x1, y1, FS);
    }
    else
    {
     // for pure saddle coil
     GUIMove(pCanvas, x2, y2, FS);
     GUIDraw(pCanvas, x4, y2, FS);
    }
}
//---------------------------------------------------------------------------
void Plot_3D_Saddle_Section
 (TCanvas* pCanvas, double x_centre, double y_centre, double zp,  double r2,
  double angle_offset, double phi_1, double phi_2, int FS)
{
    int n;
    double x1, y1, x, y, deg_rad, dphi, theta;

    deg_rad = atan(1.0)/45.0;
    dphi = (phi_2-phi_1)/100.0;

    x1 = x_centre + zp + 0.45*r2*cos(angle_offset*deg_rad)*cos(phi_1*deg_rad);
    y1 = y_centre -           r2*sin(phi_1*deg_rad);

    GUIMove(pCanvas, x1, y1, FS);

    theta = phi_1;
    for(n=1; n <= 101; ++n)
    {
        theta += dphi;
        x = x_centre + zp + 0.45*r2*cos(angle_offset*deg_rad)*cos(theta*deg_rad);
        y = y_centre - r2*sin(theta*deg_rad);

        GUIDraw(pCanvas, x, y, FS);
    }
}
//---------------------------------------------------------------------------
void Set_BIO_Graph(TCanvas *pCanvas, int width, int height,
                   double z_range, double r_range, int i, int FS)
{
    int    n;
    double mesh_scale, z[6], r[6];
    double r1, r2, x, y, x1, y1, x2, y2, x_centre, y_centre;

    mesh_gra.zr_max = (z_range > 2.0*r_range) ? z_range : 2.0*r_range;
    mesh_scale = mesh_gra.length /mesh_gra.zr_max;

    //  plot cross section in (x, y)

    GUIPen(pCanvas, clBlack, 1, FS);

    GUIMove(pCanvas, 0.25*(double)width - 1.25*r_range*mesh_scale, 0.5*(double)height, FS);
    GUIDraw(pCanvas, 0.25*(double)width + 1.25*r_range*mesh_scale, 0.5*(double)height, FS);

    GUIMove(pCanvas, 0.25*(double)width, 0.5*(double)height - 1.25*r_range*mesh_scale, FS);
    GUIDraw(pCanvas, 0.25*(double)width, 0.5*(double)height + 1.25*r_range*mesh_scale, FS);

    GUIWrite(pCanvas, 0.25*(double)width, 0.5*(double)height - 1.5*r_range*mesh_scale, "y", FS);
    GUIWrite(pCanvas, 0.25*(double)width + 1.3*r_range*mesh_scale, 0.5*(double)height, "x", FS);

    r1 = InputData[AI]->coil[i].r1*mesh_scale;
    r2 = InputData[AI]->coil[i].r2*mesh_scale;

    x = 0.25*(double)width + r2;
    y = 0.50*(double)height;
    GUIMove(pCanvas, x, y, FS);
    for(n=0; n <= 360; ++n)
    {
        x = 0.25*(double)width  + r2*cos((double)n*atan(1.0)/45.0);
        y = 0.50*(double)height - r2*sin((double)n*atan(1.0)/45.0);

        GUIDraw(pCanvas, x, y, FS);
    }

    x = 0.25*(double)width + r1;
    y = 0.50*(double)height;
    GUIMove(pCanvas, x, y, FS);
    for(n=0; n <= 360; ++n)
    {
        x = 0.25*(double)width  + r1*cos((double)n*atan(1.0)/45.0);
        y = 0.50*(double)height - r1*sin((double)n*atan(1.0)/45.0);

        GUIDraw(pCanvas, x, y, FS);
    }

    GUIPen(pCanvas, clFuchsia, 2, FS);

    x_centre = 0.25*(double)width;
    y_centre = 0.50*(double)height;

    x1 = r1*cos(InputData[AI]->coil[i].phi*atan(1.0)/45.0);
    y1 = r1*sin(InputData[AI]->coil[i].phi*atan(1.0)/45.0);
    x2 = r2*cos(InputData[AI]->coil[i].phi*atan(1.0)/45.0);
    y2 = r2*sin(InputData[AI]->coil[i].phi*atan(1.0)/45.0);

    GUIMove(pCanvas, x_centre+x1, y_centre-y1, FS);
    GUIDraw(pCanvas, x_centre+x2, y_centre-y2, FS);

    GUIMove(pCanvas, x_centre-x1, y_centre-y1, FS);
    GUIDraw(pCanvas, x_centre-x2, y_centre-y2, FS);

    GUIMove(pCanvas, x_centre+x1, y_centre+y1, FS);
    GUIDraw(pCanvas, x_centre+x2, y_centre+y2, FS);

    GUIMove(pCanvas, x_centre-x1, y_centre+y1, FS);
    GUIDraw(pCanvas, x_centre-x2, y_centre+y2, FS);

    if(InputData[AI]->coil[i].type == "saddle")
    {
      x1 = r2*cos(InputData[AI]->coil[i].phi*atan(1.0)/45.0);
      y1 = r2*sin(InputData[AI]->coil[i].phi*atan(1.0)/45.0);

      GUIMove(pCanvas, x_centre + x1, y_centre + y1, FS);
      for(n=-90; n <= 90; ++n)
       if((double)n > -InputData[AI]->coil[i].phi && (double)n < InputData[AI]->coil[i].phi)
       {
        x = r2*cos((double)n*atan(1.0)/45.0);
        y = r2*sin((double)n*atan(1.0)/45.0);

        GUIDraw(pCanvas, x_centre + x, y_centre - y, FS);
       }

       GUIDraw(pCanvas, x_centre + x1, y_centre - y1, FS);



      x1 = r2*cos(InputData[AI]->coil[i].phi*atan(1.0)/45.0);
      y1 = r2*sin(InputData[AI]->coil[i].phi*atan(1.0)/45.0);

      GUIMove(pCanvas, x_centre - x1, y_centre + y1, FS);
      for(n=-90; n <= 90; ++n)
       if((double)n > -InputData[AI]->coil[i].phi && (double)n < InputData[AI]->coil[i].phi)
       {
        x = r2*cos((double)n*atan(1.0)/45.0);
        y = r2*sin((double)n*atan(1.0)/45.0);

        GUIDraw(pCanvas, x_centre - x, y_centre - y, FS);
       }

       GUIDraw(pCanvas, x_centre - x1, y_centre - y1, FS);
    }


    //  plot cross section in (r, z)

    GUIPen(pCanvas, clBlack, 1, FS);

    GUIMove(pCanvas, 0.7*(double)width - 0.75*z_range*mesh_scale, 0.5*(double)height, FS);
    GUIDraw(pCanvas, 0.7*(double)width + 0.75*z_range*mesh_scale, 0.5*(double)height, FS);

    GUIMove(pCanvas, 0.7*(double)width, 0.5*(double)height - 1.25*r_range*mesh_scale, FS);
    GUIDraw(pCanvas, 0.7*(double)width, 0.5*(double)height + 1.25*r_range*mesh_scale, FS);

    GUIWrite(pCanvas, 0.7*(double)width, 0.5*(double)height - 1.5*r_range*mesh_scale, "r", FS);
    GUIWrite(pCanvas, 0.7*(double)width + 0.8*z_range*mesh_scale, 0.5*(double)height, "z", FS);

    GUIPen(pCanvas, clFuchsia, 2, FS);

    z[1] = 0.7*(double)width  -0.5*InputData[AI]->coil[i].length*mesh_scale;
    r[1] = 0.5*(double)height -    InputData[AI]->coil[i].r1*mesh_scale;

    z[2] = 0.7*(double)width  -0.5*InputData[AI]->coil[i].length*mesh_scale;
    r[2] = 0.5*(double)height -    InputData[AI]->coil[i].r2*mesh_scale;

    z[3] = 0.7*(double)width  +0.5*InputData[AI]->coil[i].length*mesh_scale;
    r[3] = 0.5*(double)height -    InputData[AI]->coil[i].r2*mesh_scale;

    z[4] = 0.7*(double)width  +0.5*InputData[AI]->coil[i].length*mesh_scale;
    r[4] = 0.5*(double)height -    InputData[AI]->coil[i].r1*mesh_scale;

    z[5] = 0.7*(double)width  -0.5*InputData[AI]->coil[i].length*mesh_scale;
    r[5] = 0.5*(double)height -    InputData[AI]->coil[i].r1*mesh_scale;

    GUIMove(pCanvas, z[1], r[1], FS);
    GUIDraw(pCanvas, z[2], r[2], FS);
    if(InputData[AI]->coil[i].type == "toroidal")
        GUIDraw(pCanvas, z[3], r[3], FS);
    else
        GUIMove(pCanvas, z[3], r[3], FS);
    GUIDraw(pCanvas, z[4], r[4], FS);
    GUIDraw(pCanvas, z[5], r[5], FS);


    z[1] = 0.7*(double)width  - 0.5*InputData[AI]->coil[i].length*mesh_scale;
    r[1] = 0.5*(double)height +     InputData[AI]->coil[i].r1*mesh_scale;

    z[2] = 0.7*(double)width  - 0.5*InputData[AI]->coil[i].length*mesh_scale;
    r[2] = 0.5*(double)height +     InputData[AI]->coil[i].r2*mesh_scale;

    z[3] = 0.7*(double)width  + 0.5*InputData[AI]->coil[i].length*mesh_scale;
    r[3] = 0.5*(double)height +     InputData[AI]->coil[i].r2*mesh_scale;

    z[4] = 0.7*(double)width  + 0.5*InputData[AI]->coil[i].length*mesh_scale;
    r[4] = 0.5*(double)height +     InputData[AI]->coil[i].r1*mesh_scale;

    z[5] = 0.7*(double)width  - 0.5*InputData[AI]->coil[i].length*mesh_scale;
    r[5] = 0.5*(double)height +     InputData[AI]->coil[i].r1*mesh_scale;

    GUIMove(pCanvas, z[1], r[1], FS);
    GUIDraw(pCanvas, z[2], r[2], FS);
    if(InputData[AI]->coil[i].type == "toroidal")
        GUIDraw(pCanvas, z[3], r[3], FS);
    else
        GUIMove(pCanvas, z[3], r[3], FS);
    GUIDraw(pCanvas, z[4], r[4], FS);
    GUIDraw(pCanvas, z[5], r[5], FS);


    if(InputData[AI]->coil[i].type == "saddle")
    {
        double z_left, z_right, r_plus, r_minus;

        z_left  = 0.7*(double)width  - 0.5*InputData[AI]->coil[i].length*mesh_scale;
        z_right = 0.7*(double)width  + 0.5*InputData[AI]->coil[i].length*mesh_scale;

        r_plus  = 0.5*(double)height -     InputData[AI]->coil[i].r2*mesh_scale;
        r_minus = 0.5*(double)height +     InputData[AI]->coil[i].r2*mesh_scale;

        GUIMove(pCanvas, z_left, r_plus, FS);
        GUIDraw(pCanvas, z_left, r_minus, FS);

        GUIMove(pCanvas, z_right, r_plus, FS);
        GUIDraw(pCanvas, z_right, r_minus, FS);
    }
}
//---------------------------------------------------------------------------
void Plot_CDM_Deflector(TImage* Image1, int kc, int FS)
{
    int     i, width, height, num_ele;
    double  z_range, r_range;
    String  title, caption = "Electrostatic Deflector -";

    AI = OpticsAber->FindIndexOfActiveFile();
    if(AI > 0) OpticsAber->Find_Input_File_Type(InputData[AI]->RichEdit1);

    Read_DeflElectrode_data(&num_ele);

    TCanvas *pCanvas = Image1->Canvas;

    //  set and draw plot box

    width = Image1->Width;
    height= Image1->Height;

    TRect NewRect = Rect(0, 0, width, height);
    if(kc == 1)
        pCanvas->Brush->Color = clWhite;
    else
        pCanvas->Brush->Color = clBtnFace;

    pCanvas->FillRect(NewRect);

    Set_CDM_Plot_Box(Image1, box, num_ele, &z_range, &r_range, FS);
    Draw_Plot_Box(pCanvas,  box[0], 0, FS);

    for(i=1; i <= num_ele; ++i)
      Set_CDM_Graph(pCanvas, width, height, z_range, r_range, i, FS);

    Image1->Visible = true;
    Image1->Enabled = true;
    Image1->Transparent = false;
}
//---------------------------------------------------------------------------
void Set_CDM_Plot_Box(TImage* Image1, PlotBox box[], int num_ele,
                      double* z_range, double* r_range, int FS)
{
    int i, width, height;
    double zmin, zmax, rmax;

    //  set box for plot

    width  = Image1->Width;
    height = Image1->Height;

    box[0].xl = 0.0;
    box[0].yt = 0.0;
    box[0].xr = (double)width -2.0;
    box[0].yb = (double)height-2.0;

    //  z and r ranges of mash and the max. of them

    zmin = InputData[AI]->electrode[1].z1;
    zmax = InputData[AI]->electrode[1].z2;
    *r_range = (InputData[AI]->electrode[1].r2 > InputData[AI]->electrode[1].r1) ? InputData[AI]->electrode[1].r2 : InputData[AI]->electrode[1].r1;
    for(i=2; i <= num_ele; ++i)
    {
     if(zmin > InputData[AI]->electrode[i].z1) zmin = InputData[AI]->electrode[i].z1;
     if(zmax < InputData[AI]->electrode[i].z2) zmax = InputData[AI]->electrode[i].z2;

     rmax = (InputData[AI]->electrode[i].r2 > InputData[AI]->electrode[i].r1) ? InputData[AI]->electrode[i].r2 : InputData[AI]->electrode[i].r1;

     if(*r_range < rmax) *r_range = rmax;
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

    *z_range = zmax-zmin;
    if(InputData[AI]->coor.symmetry > 0) *z_range *= 2.0;

    if(*z_range / (*r_range*2.0) > mesh_gra.aspect_ratio)
        mesh_gra.length = 0.3*width;
    else
        mesh_gra.length = 0.4*height;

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
void Set_CDM_Graph(TCanvas *pCanvas, int width, int height,
                   double z_range, double r_range, int i, int FS)
{
    int    n;
    double mesh_scale;
    double x_centre, y_centre, axis_length, angle_offset, x_axis_length, y_axis_length, z_axis_length;
    double r1, r2, theta1, theta2, x, y, x1, y1, x2, y2, deg_rad;
    double th_11, th_21, th_12, th_22, th_13, th_23, th_14, th_24;
    double angle_map1, angle_map2, phi_1, phi_2, phi_3, phi_4, zl, zr;


    mesh_gra.zr_max = (z_range > 2.0*r_range) ? z_range : 2.0*r_range;
    mesh_scale = mesh_gra.length /mesh_gra.zr_max;

    //  plot cross section in (x, y)

    x_centre    = 0.25*(double)width;
    y_centre    = 0.50*(double)height;
    axis_length = 2.5*r_range*mesh_scale;

    GUIPen(pCanvas, clBlack, 1, FS);

    GUIMove(pCanvas, x_centre - 0.5*axis_length, y_centre, FS);
    GUIDraw(pCanvas, x_centre + 0.5*axis_length, y_centre, FS);

    GUIMove(pCanvas, x_centre, y_centre - 0.5*axis_length, FS);
    GUIDraw(pCanvas, x_centre, y_centre + 0.5*axis_length, FS);
    
    GUIFont(pCanvas, clBlack, 8, "Courier New", FS);

    GUIWrite(pCanvas, x_centre,                   y_centre - 0.6*axis_length, "y", FS);
    GUIWrite(pCanvas, x_centre+ 0.5*axis_length,  y_centre,                   "x", FS);

    //  plot each electrode in (x, y) plane

    deg_rad = atan(1.0)/45.0;

    r1     = InputData[AI]->electrode[i].r1*mesh_scale;
    r2     = InputData[AI]->electrode[i].r2*mesh_scale;
    theta1 = InputData[AI]->electrode[i].theta1/deg_rad;
    theta2 = InputData[AI]->electrode[i].theta2/deg_rad;

    GUIPen(pCanvas, clFuchsia, 2, FS);

    Plot_Electrode_Cross_Section(pCanvas, x_centre, y_centre, r1, r2, theta1, theta2, FS);
    Plot_Electrode_Cross_Section(pCanvas, x_centre, y_centre, r1, r2, 180.0-theta2, 180.0-theta1, FS);
    Plot_Electrode_Cross_Section(pCanvas, x_centre, y_centre, r1, r2, 180.0+theta1, 180.0+theta2, FS);
    Plot_Electrode_Cross_Section(pCanvas, x_centre, y_centre, r1, r2, -theta2, -theta1, FS);


    //  plot 3D structure in (r, z)

    angle_offset  = 15.0;   // degree

    x_centre      = 0.70*(double)width;
    y_centre      = 0.50*(double)height;

    x_axis_length = 0.5*r_range*mesh_scale;
    y_axis_length = 2.5*r_range*mesh_scale;
    z_axis_length = 1.5*z_range*mesh_scale;

    GUIPen(pCanvas, clBlack, 1, FS);

    GUIMove(pCanvas, x_centre - 0.5*z_axis_length, y_centre, FS);
    GUIDraw(pCanvas, x_centre + 0.5*z_axis_length, y_centre, FS);

    GUIMove(pCanvas, x_centre, y_centre, FS);
    GUIDraw(pCanvas, x_centre + x_axis_length*cos(angle_offset*deg_rad), y_centre - x_axis_length*sin(angle_offset*deg_rad), FS);

    GUIMove(pCanvas, x_centre, y_centre - 0.5*y_axis_length, FS);
    GUIDraw(pCanvas, x_centre, y_centre + 0.5*y_axis_length, FS);

    GUIWrite(pCanvas, x_centre + x_axis_length*cos(angle_offset*deg_rad), y_centre - 2.5*x_axis_length*sin(angle_offset*deg_rad), "x", FS);
    GUIWrite(pCanvas, x_centre, y_centre - 0.6*y_axis_length, "y", FS);
    GUIWrite(pCanvas, x_centre + 0.52*z_axis_length, y_centre, "z", FS);

    GUIPen(pCanvas, clFuchsia, 2, FS);

    angle_map1 = 75.0/90.0;
    angle_map2 = 105.0/90.0;

    th_11 = 15.0  +      theta1 *angle_map1;
    th_21 = 15.0  +      theta2 *angle_map1;

    th_12 = 90.0  +(90.0-theta2)*angle_map2;
    th_22 = 90.0  +(90.0-theta1)*angle_map2;

    th_13 = 195.0 +      theta1*angle_map1;
    th_23 = 195.0 +      theta2*angle_map1;

    th_14 = 270.0 +(90.0-theta2)*angle_map2;
    th_24 = 270.0 +(90.0-theta1)*angle_map2;

    zl = InputData[AI]->electrode[i].z1*mesh_scale;
    zr = InputData[AI]->electrode[i].z2*mesh_scale;

    Plot_3D_Electrode(pCanvas, x_centre, y_centre, zl, zr, r1, r2, angle_offset, th_11, th_21, FS);
    Plot_3D_Electrode(pCanvas, x_centre, y_centre, zl, zr, r1, r2, angle_offset, th_12, th_22, FS);
    Plot_3D_Electrode(pCanvas, x_centre, y_centre, zl, zr, r1, r2, angle_offset, th_13, th_23, FS);
    Plot_3D_Electrode(pCanvas, x_centre, y_centre, zl, zr, r1, r2, angle_offset, th_14, th_24, FS);

    if(InputData[AI]->coor.symmetry > 0)
    {
     Plot_3D_Electrode(pCanvas, x_centre, y_centre, -zl, -zr, r1, r2, angle_offset, th_11, th_21, FS);
     Plot_3D_Electrode(pCanvas, x_centre, y_centre, -zl, -zr, r1, r2, angle_offset, th_12, th_22, FS);
     Plot_3D_Electrode(pCanvas, x_centre, y_centre, -zl, -zr, r1, r2, angle_offset, th_13, th_23, FS);
     Plot_3D_Electrode(pCanvas, x_centre, y_centre, -zl, -zr, r1, r2, angle_offset, th_14, th_24, FS);
    }
}
//---------------------------------------------------------------------------
void Plot_Electrode_Cross_Section
 (TCanvas* pCanvas, double x_centre, double y_centre, double r1, double r2,
  double theta1, double theta2, int FS)
{
    int n;
    double x1_1, y1_1, x1_2, y1_2, x2_1, y2_1, x2_2, y2_2, x, y, deg_rad, dth, theta;

    deg_rad = atan(1.0)/45.0;
    dth = (theta2-theta1)/100.0;

    x1_1 = x_centre + r1*cos(theta1*deg_rad);
    y1_1 = y_centre - r1*sin(theta1*deg_rad);

    x1_2 = x_centre + r1*cos(theta2*deg_rad);
    y1_2 = y_centre - r1*sin(theta2*deg_rad);

    x2_1 = x_centre + r2*cos(theta1*deg_rad);
    y2_1 = y_centre - r2*sin(theta1*deg_rad);

    x2_2 = x_centre + r2*cos(theta2*deg_rad);
    y2_2 = y_centre - r2*sin(theta2*deg_rad);


    GUIMove(pCanvas, x1_1, y1_1, FS);

    theta = theta1;
    for(n=1; n <= 101; ++n)
    {
        theta += dth;
        x = x_centre + r1*cos(theta*deg_rad);
        y = y_centre - r1*sin(theta*deg_rad);

        GUIDraw(pCanvas, x, y, FS);
    }

    GUIMove(pCanvas, x2_1, y2_1, FS);

    theta = theta1;
    for(n=1; n <= 101; ++n)
    {
        theta += dth;
        x = x_centre + r2*cos(theta*deg_rad);
        y = y_centre - r2*sin(theta*deg_rad);

        GUIDraw(pCanvas, x, y, FS);
    }

    GUIMove(pCanvas, x1_1, y1_1, FS);
    GUIDraw(pCanvas, x2_1, y2_1, FS);

    GUIMove(pCanvas, x1_2, y1_2, FS);
    GUIDraw(pCanvas, x2_2, y2_2, FS);
}
//---------------------------------------------------------------------------
void Plot_3D_Electrode
 (TCanvas* pCanvas, double x_centre, double y_centre, double zl, double zr,
  double r1, double r2, double angle_offset, double th_1, double th_2, int FS)
{
    int n;
    double x1, y1, x2, y2, x3, y3, x4, y4, x, y, deg_rad, dth, theta;

    deg_rad = atan(1.0)/45.0;

    x1 = x_centre + zl + 0.45*r1*cos(angle_offset*deg_rad)*cos(th_1*deg_rad);
    y1 = y_centre -           r1*sin(th_1*deg_rad);

    x2 = x_centre + zl + 0.45*r1*cos(angle_offset*deg_rad)*cos(th_2*deg_rad);
    y2 = y_centre -           r1*sin(th_2*deg_rad);

    x3 = x_centre + zr + 0.45*r2*cos(angle_offset*deg_rad)*cos(th_1*deg_rad);
    y3 = y_centre -           r2*sin(th_1*deg_rad);

    x4 = x_centre + zr + 0.45*r2*cos(angle_offset*deg_rad)*cos(th_2*deg_rad);
    y4 = y_centre -           r2*sin(th_2*deg_rad);

    GUIMove(pCanvas, x1, y1, FS);
    GUIDraw(pCanvas, x3, y3, FS);

    GUIMove(pCanvas, x2, y2, FS);
    GUIDraw(pCanvas, x4, y4, FS);


    if(InputData[AI]->coor.symmetry > 0 && (zl == 0.0 || zr == 0.0)) return;

    dth = (th_2-th_1)/100.0;

    GUIMove(pCanvas, x1, y1, FS);

    theta = th_1;
    for(n=1; n <= 101; ++n)
    {
        theta += dth;
        x = x_centre + zl + 0.45*r1*cos(angle_offset*deg_rad)*cos(theta*deg_rad);
        y = y_centre -           r1*sin(theta*deg_rad);

        GUIDraw(pCanvas, x, y, FS);
    }

    GUIMove(pCanvas, x3, y3, FS);

    theta = th_1;
    for(n=1; n <= 101; ++n)
    {
        theta += dth;
        x = x_centre + zr + 0.45*r2*cos(angle_offset*deg_rad)*cos(theta*deg_rad);
        y = y_centre -           r2*sin(theta*deg_rad);

        GUIDraw(pCanvas, x, y, FS);
    }
}


