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
#include "AberGRA.h"
#include "MagLens.h"
#include "EleLens.h"
#include "MagLens.h"
#include "IntImage.h"

const double ETA = 1.7589e11;
const double AK  = sqrt(ETA/2.0);
const Complex WI = Complex (0.0, 1.0);
const Complex W0 = Complex (0.0, 0.0);

AberFlags          flag;
AutofocusVariables af;

//---------------------------------------------------------------------------
void Compute_Focusing_Fields_and_Rays()
{
    Divide_Column_Into_Field_Regions ();

    Reset_Number_Of_Intervals ();

    Set_Mag_and_Elec_Lens_Fields ();

    Set_RK_Interval_Length ();

    Compute_Rays_Ra_and_Rb ();

    Compute_M_and_Theta ();

    Compute_Complex_Rays_Wa_and_Wb ();
}
//---------------------------------------------------------------------------
void Divide_Column_Into_Field_Regions ()
{
    int    n, element_counter = 0;
    double z1, z2, za[21], zb[21];

    InputData[AI]->column.nj = InputData[AI]->column.nj_ini;
    
    //  calculate field range of all the lenses and deflectors

    for(n=1; n <= InputData[AI]->column.nleb; ++n)
    {
         InputData[AI]->mlens[n].Set_Field_Range_Of_Mag_Lens(&z1, &z2);
        za[++element_counter] = z1;
        zb[  element_counter] = z2;
    }

    for(n=1; n <= InputData[AI]->column.nlev; ++n)
    {
         InputData[AI]->elens[n].Set_Field_Range_Of_Ele_Lens(&z1, &z2);
        za[++element_counter] = z1;
        zb[  element_counter] = z2;
    }

    for(n=1; n <= InputData[AI]->column.ndem; ++n)
    {
        InputData[AI]->maindef[n].Set_Field_Range_Of_Deflector(&z1, &z2);
        za[++element_counter] = z1;
        zb[  element_counter] = z2;
    }

    for(n=1; n <= InputData[AI]->column.ndes; ++n)
    {
        InputData[AI]->subdef[n].Set_Field_Range_Of_Deflector(&z1, &z2);
        za[++element_counter] = z1;
        zb[  element_counter] = z2;
    }

    for(n=1; n <= InputData[AI]->column.ndet; ++n)
    {
        InputData[AI]->tertdef[n].Set_Field_Range_Of_Deflector(&z1, &z2);
        za[++element_counter] = z1;
        zb[  element_counter] = z2;
    }

    //  check if all lens fields are outside the region between zo and zi

    if ( InputData[AI]->type.nasymp_ob == 0 && InputData[AI]->type.nasymp_im)
    Check_If_Lens_Fields_Outsiade_Zoi (element_counter, za, zb);


    //  divide column into several field regions

    Set_Field_Regions (element_counter, za, zb);

    //  if no image plane defined in .dat file,
    //  set image plane at the right-hand boundary of the overall field

    if(InputData[AI]->focus.mcr == 0) InputData[AI]->focus.zia = InputData[AI]->zoi.zb;
}
//---------------------------------------------------------------------------
void Check_If_Lens_Fields_Outsiade_Zoi
    (int element_counter, double za[], double zb[])
{
    int n, out = 1;
    String message;

    for(n = 1; n <= element_counter; ++n)
        if(InputData[AI]->focus.mcr == 0)
        {
            //  if no image plane defined or found,
            //  and any lens field's zb >= zo, set flag out = 0

            if(zb[n] >= InputData[AI]->focus.zoa)
            {
                out = 0;
                break;
            }
        }
        else
        {
            //  if image plane(s) defined or found,
            //  and any lens field's za > zi and zb > zo, set flag out = 0

            if(za[n] < InputData[AI]->focus.zia && zb[n] > InputData[AI]->focus.zoa) out = 0;
            break;
        }

    //  if no focus lenses are defined between the object and image planes,
    //  give error message and exit

    if(out)
    {
        InputData[AI]->ListBox1->Items->Add("All the lenses are outside Zo ~ Zi region");
        throw Exception(": All the lenses are outside Zo ~ Zi region");
    }
}
//---------------------------------------------------------------------------
void Set_Field_Regions
    (int element_counter, double za[], double zb[])
{
    int    n, nel_start, nel_end;
    double za_sort[21], zb_sort[21];

    //  sort za[] and zb[] in z increasing order

    for(n=element_counter; n >= 1; --n)
        za_sort[n] = Za_or_Zb_Max (za, 1, element_counter);

    for(n=element_counter; n >= 1; --n)
        zb_sort[n] = Za_or_Zb_Max (zb, 1, element_counter);


    //  initialize the number of field regions

    InputData[AI]->region.num = 1;


    //  initialize ref. number of the first element, which is wholely
    //  or partially located between the object and image planes, to zero

    nel_start = 0;


    //  set ref. number of the first element to be considered
    //  set        the starting z-position of field region- 1
    //  initialize the ending   z-position of field region- 1

    for(n=1; n <= element_counter; ++n)
        if(zb_sort[n] > InputData[AI]->focus.zoa)
        {
            nel_start = n;
            InputData[AI]->region.za[1] = za_sort[n];
            InputData[AI]->region.zb[1] = zb_sort[n];
            break;
        }


    //  set ref. number of the last element to be considered

    if(InputData[AI]->focus.mcr == 0)

    //  if no image plane defined or found, the last element is considered
    //  for the computation

    nel_end = element_counter;

    else
    {
        //  if image plane(s) defined or found,
        //  initialize ref. number of the last element, which is wholely
        //  or partially located between the object and image planes, to zero

        nel_end = 0;

        //  set ref. number of the last element to be considered

        for(n=1; n <= element_counter; ++n)
            if(za_sort[n] <   InputData[AI]->focus.zia)  nel_end = n;
    }


    //  set ending z-position of field region n
    //  or set the next field region

    for(n=nel_start+1; n <= nel_end; ++n)
        if(za_sort[n] <= zb_sort[n-1]) InputData[AI]->region.zb[InputData[AI]->region.num] = zb_sort[n];
        else
        {
            InputData[AI]->region.zb[InputData[AI]->region.num] = zb_sort[n-1];

            ++InputData[AI]->region.num;
            InputData[AI]->region.za[InputData[AI]->region.num] = za_sort[n];
            InputData[AI]->region.zb[InputData[AI]->region.num] = zb_sort[n];
        }


    //  reset InputData[AI]->region.za[] and InputData[AI]->region.zb[], considering object and image planes

    for(n=1; n <= InputData[AI]->region.num; ++n)
    {
        if ( InputData[AI]->type.nasymp_ob == 0)
        InputData[AI]->region.za[n] = (InputData[AI]->region.za[n] > InputData[AI]->focus.zoa) ? InputData[AI]->region.za[n] : InputData[AI]->focus.zoa;

        if(InputData[AI]->focus.mcr > 0 && InputData[AI]->type.nasymp_im == 0)
        InputData[AI]->region.zb[n] = (InputData[AI]->region.zb[n] < InputData[AI]->focus.zia) ? InputData[AI]->region.zb[n] : InputData[AI]->focus.zia;
    }

    if ( InputData[AI]->type.n_clens) InputData[AI]->region.za[1] = InputData[AI]->focus.zoa;


    //  set z range of all field regions

    InputData[AI]->zoi.za =  InputData[AI]->region.za[1];
    InputData[AI]->zoi.zb =  InputData[AI]->region.zb[InputData[AI]->region.num];


    if(InputData[AI]->focus.mcr == 0)
    {
        if ( InputData[AI]->type.nasymp_ob == 0)      InputData[AI]->focus.zmin = InputData[AI]->focus.zoa;
        else if ( InputData[AI]->zoi.za < InputData[AI]->focus.zoa)  InputData[AI]->focus.zmin = InputData[AI]->zoi.za;
        else                           InputData[AI]->focus.zmin = InputData[AI]->focus.zoa;

        InputData[AI]->focus.zmax = InputData[AI]->zoi.zb;
    }
    else
    {
        // HL 9/9/02
        if ( InputData[AI]->type.nasymp_ob == 1 && InputData[AI]->focus.zoa < InputData[AI]->zoi.za ) InputData[AI]->type.nasymp_ob == 0;
        if ( InputData[AI]->type.nasymp_im == 1 && InputData[AI]->focus.zia > InputData[AI]->zoi.zb ) InputData[AI]->type.nasymp_im == 0;

        if ( InputData[AI]->type.nasymp_ob == 0)      InputData[AI]->focus.zmin = InputData[AI]->focus.zoa;
        else if ( InputData[AI]->zoi.za < InputData[AI]->focus.zoa)  InputData[AI]->focus.zmin = InputData[AI]->zoi.za;
        else                           InputData[AI]->focus.zmin = InputData[AI]->focus.zoa;

        if ( InputData[AI]->type.nasymp_im == 0)      InputData[AI]->focus.zmax = InputData[AI]->focus.zia;
        else if ( InputData[AI]->zoi.zb > InputData[AI]->focus.zia)  InputData[AI]->focus.zmax = InputData[AI]->zoi.zb;
        else                           InputData[AI]->focus.zmax = InputData[AI]->focus.zia;
    }

}
//---------------------------------------------------------------------------
double Za_or_Zb_Max (double za[], int istart, int iend)
{
    double za_max;
    int    i, mi;

    za_max = -1.e20;

    for(i=istart; i <= iend; ++i)
        if(za[i] > za_max)
        {
            za_max = za[i];
            mi = i;
        }

        za[mi] = -1.e20;
        return za_max;
}
//---------------------------------------------------------------------------
void Reset_Number_Of_Intervals ()
{
    int j, n;

    //  initial z ref. number (InputData[AI]->aux.j_ap)   of real aperture position
    //          z ref. number (InputData[AI]->aux.j_zc[]) of int. image position

    InputData[AI]->aux.j_ap = 0;
    for(n=0; n <= InputData[AI]->focus.mcr; ++n) InputData[AI]->aux.j_zc[n] = 0;


    //  initial flag InputData[AI]->aux.ap_test[n] = 0 (no real aperture at drift region n)
    //          flag InputData[AI]->aux.zc_test[n] = 0 (no int. image    at drift region n)

    for(n=0; n <= 20; ++n) InputData[AI]->aux.ap_test[n] = InputData[AI]->aux.zc_test[n] = 0;


    // assign the initial numbers of intervals for different field regions

    Set_Initial_NJ_For_Field_Regions ();


    //  initialize z for each drift region

    Set_Z_For_Drift_Regions ();


    //  initialize z with uniform interval for each field region

    Set_Z_For_Field_Regions ();

    //  set zm = z coordinates for mid-points

    for (j = 1; j < InputData[AI]->column.nj; ++j)
        InputData[AI]->rays.zm[j] = 0.5*(InputData[AI]->rays.z[j]+InputData[AI]->rays.z[j+1]);

    InputData[AI]->rays.zm[InputData[AI]->column.nj] = InputData[AI]->rays.z[InputData[AI]->column.nj];

}
//---------------------------------------------------------------------------
void Set_Initial_NJ_For_Field_Regions ()
{
    int    n, intervals_column, intervals_field, intervals_num_1,
           ap_drift, zc_drift;
    double width_reg[21], width_total;


    //  set the initial number of intervals of whole column

    intervals_column = InputData[AI]->column.nj-1;


    //  initialize the number of additional drift regions due to zap and zcr

    ap_drift = zc_drift = 0;

    //  check if a real aperture located at a drift region

    if(InputData[AI]->focus.nap == 1) Check_If_Zap_In_Drift_Region (&ap_drift);

    //  check if intermediate images located at drift regions

    if(InputData[AI]->focus.mcr > 1) Check_If_Zcr_In_Rrift_Region (&zc_drift);


    //  set the initial number of intervals of all field regions, by assuming
    //  that
    //  (1) the number of drift regions connecting the field regions
    //      = InputData[AI]->region.num - 1 + (ap_drift + zc_drift)
    //  (2) two intervals for each drift region

    intervals_field = intervals_column
                   -2*( InputData[AI]->region.num - 1 + (ap_drift + zc_drift) );


    //  set the width of each field region:        width_reg[n]
    //      the total width of all field regions:  width_total

    width_total = 0.0;
    for(n=1; n <= InputData[AI]->region.num; ++n)
    {
        width_reg[n] = (InputData[AI]->region.zb[n]-InputData[AI]->region.za[n]);
        width_total += (InputData[AI]->region.zb[n]-InputData[AI]->region.za[n]);
    }


    //  set the numbers of intervals for field region (1 ~ num-1)
    //      the total number of intervals of field region (1 ~ num-1)

    intervals_num_1 = 0;
    for(n=1; n <= InputData[AI]->region.num-1; ++n)
    {
        InputData[AI]->region.interval[n] = (int) ( width_reg[n]/width_total * intervals_field );

        if(InputData[AI]->region.interval[n]%2) --InputData[AI]->region.interval[n];

        intervals_num_1 += InputData[AI]->region.interval[n];
    }

    //  set the number of intervals for the last field region

    InputData[AI]->region.interval[InputData[AI]->region.num] = intervals_field - intervals_num_1;


    //  set the number of computation points of each field region

    for(n=1; n <= InputData[AI]->region.num; ++n) InputData[AI]->region.nj[n] = InputData[AI]->region.interval[n]+1;
}
//---------------------------------------------------------------------------
void Check_If_Zap_In_Drift_Region (int *ap_drift)
{
    int n;

    for(n=1; n <= InputData[AI]->region.num-1; ++n)
        if(InputData[AI]->focus.zap > InputData[AI]->region.zb[n] && InputData[AI]->focus.zap < InputData[AI]->region.za[n+1])
        {
            //  if a real aperture is inside drift region n
            //  set flags InputData[AI]->aux.ap_test[n] and ap_drift to 1,

            InputData[AI]->aux.ap_test[n] = 1;
            *ap_drift   = 1;
        }
}
//---------------------------------------------------------------------------
void Check_If_Zcr_In_Rrift_Region (int *zc_drift)
{
    int n, m;

    for(n=1; n <= InputData[AI]->region.num-1; ++n)
        for(m=1; m <=   InputData[AI]->focus.mcr; ++m)
            if(InputData[AI]->focus.zcr[m] > InputData[AI]->region.zb[n]
            && InputData[AI]->focus.zcr[m] < InputData[AI]->region.za[n+1])
            {
                //  if zcr[m] is inside drift region n
                //  set flags InputData[AI]->aux.zc_test[n] to 1,
                //  store zcr[m] into InputData[AI]->aux.zcr[n]
                //  increment the number of the additional drift regions

                InputData[AI]->aux.zc_test[n] = 1;
                InputData[AI]->aux.zcr[n]     = InputData[AI]->focus.zcr[m];
                ++(*zc_drift);
            }
}
//---------------------------------------------------------------------------
void Set_Z_For_Drift_Regions ()
{
    int    n, n_drift, j;
    double h;


  //  initialize z with 2 intervals for a drift region without zap and zcr,
  //                    4 intervals for a drift region with zap or zcr, and
  //                    6 intervals for a drift region with zap and zcr


    n_drift = InputData[AI]->region.nj[1];
    for(n=1; n <= InputData[AI]->region.num-1; ++n)
        if(InputData[AI]->aux.ap_test[n] == 1 && InputData[AI]->aux.zc_test[n] == 0)
        {
            InputData[AI]->rays.z[n_drift+1] = InputData[AI]->region.zb[n] + (InputData[AI]->focus.zap-InputData[AI]->region.zb[n])/2.0;
            InputData[AI]->rays.z[n_drift+2] = InputData[AI]->focus.zap;
            InputData[AI]->rays.z[n_drift+3] = InputData[AI]->focus.zap    + (InputData[AI]->region.za[n+1]-InputData[AI]->focus.zap)/2.0;


            // record the ref. number of aperture position

            InputData[AI]->aux.j_ap = n_drift+2;

            n_drift += InputData[AI]->region.nj[n+1] + 3;
        }
        else if(InputData[AI]->aux.ap_test[n] == 0 && InputData[AI]->aux.zc_test[n] == 1)
        {
            InputData[AI]->rays.z[n_drift+1] = InputData[AI]->region.zb[n] + (InputData[AI]->aux.zcr[n]-InputData[AI]->region.zb[n])/2.0;
            InputData[AI]->rays.z[n_drift+2] = InputData[AI]->aux.zcr[n];
            InputData[AI]->rays.z[n_drift+3] = InputData[AI]->aux.zcr[n]   + (InputData[AI]->region.za[n+1]-InputData[AI]->aux.zcr[n])/2.0;


            // record the ref. number of intermediate image position

            for(j=1; j <=   InputData[AI]->focus.mcr; ++j)
                if(InputData[AI]->aux.zcr[n] == InputData[AI]->focus.zcr[j]) InputData[AI]->aux.j_zc[j] = n_drift+2;

            n_drift += InputData[AI]->region.nj[n+1] + 3;
        }
        else if(InputData[AI]->aux.ap_test[n] == 1 && InputData[AI]->aux.zc_test[n] == 1)
        {
            if(InputData[AI]->focus.zap < InputData[AI]->aux.zcr[n])
            {
                InputData[AI]->rays.z[n_drift+1] = InputData[AI]->region.zb[n] + (InputData[AI]->focus.zap-InputData[AI]->region.zb[n])/2.0;
                InputData[AI]->rays.z[n_drift+2] = InputData[AI]->focus.zap;
                InputData[AI]->rays.z[n_drift+3] = InputData[AI]->focus.zap    + (InputData[AI]->aux.zcr[n]-InputData[AI]->focus.zap)/2.0;
                InputData[AI]->rays.z[n_drift+4] = InputData[AI]->aux.zcr[n];
                InputData[AI]->rays.z[n_drift+5] = InputData[AI]->aux.zcr[n]   + (InputData[AI]->region.za[n+1]-InputData[AI]->aux.zcr[n])/2.0;


                // record the ref. number of aperture position

                InputData[AI]->aux.j_ap = n_drift+2;

                // record the ref. number of intermediate image position

                for(j=1; j <= InputData[AI]->focus.mcr; ++j)
                    if(InputData[AI]->aux.zcr[n] == InputData[AI]->focus.zcr[j])
                        InputData[AI]->aux.j_zc[j] = n_drift+4;
            }
            else if(InputData[AI]->focus.zap > InputData[AI]->aux.zcr[n])
            {
                InputData[AI]->rays.z[n_drift+1] = InputData[AI]->region.zb[n] + (InputData[AI]->aux.zcr[n]-InputData[AI]->region.zb[n])/2.0;
                InputData[AI]->rays.z[n_drift+2] = InputData[AI]->aux.zcr[n];
                InputData[AI]->rays.z[n_drift+3] = InputData[AI]->aux.zcr[n]   + (InputData[AI]->focus.zap-InputData[AI]->aux.zcr[n])/2.0;
                InputData[AI]->rays.z[n_drift+4] = InputData[AI]->focus.zap;
                InputData[AI]->rays.z[n_drift+5] = InputData[AI]->focus.zap    + (InputData[AI]->region.za[n+1]-InputData[AI]->focus.zap)/2.0;


                // record the ref. number of intermediate image position

                for(j=1; j <= InputData[AI]->focus.mcr; ++j)
                    if(InputData[AI]->aux.zcr[n] == InputData[AI]->focus.zcr[j])
                        InputData[AI]->aux.j_zc[j] = n_drift+2;

                // record the ref. number of aperture position

                InputData[AI]->aux.j_ap = n_drift+4;
            }

            n_drift += InputData[AI]->region.nj[n+1] + 5;
        }
        else
        {
            h = (InputData[AI]->region.za[n+1]-InputData[AI]->region.zb[n])/2.0;
            InputData[AI]->rays.z[n_drift+1] = InputData[AI]->region.zb[n] + h;

            n_drift += InputData[AI]->region.nj[n+1] + 1;
        }
}
//---------------------------------------------------------------------------
void Set_Z_For_Field_Regions ()
{
    int   n, j, j1, j_start, j_end;
    double h;

    j1 = 0;
    for(n=1; n <= InputData[AI]->region.num; ++n)
    {
             if(InputData[AI]->aux.ap_test[n-1] + InputData[AI]->aux.zc_test[n-1] == 0) j_start = j1 + 1;
        else if(InputData[AI]->aux.ap_test[n-1] + InputData[AI]->aux.zc_test[n-1] == 1) j_start = j1 + 3;
        else if(InputData[AI]->aux.ap_test[n-1] * InputData[AI]->aux.zc_test[n-1] == 1) j_start = j1 + 5;

        j_end   = j_start + InputData[AI]->region.nj[n];

        h = (InputData[AI]->region.zb[n]-InputData[AI]->region.za[n])/(double)InputData[AI]->region.interval[n];

        for (j=j_start; j <= j_end-1; ++j)
            if(j == j_start )      InputData[AI]->rays.z[j] = InputData[AI]->region.za[n];
            else if(j == j_end-1 ) InputData[AI]->rays.z[j] = InputData[AI]->region.zb[n];
            else                   InputData[AI]->rays.z[j] = InputData[AI]->rays.z[j-1] + h;

        j1 = j_end;
    }
}
//---------------------------------------------------------------------------
void Adjust_Integration_Intervals(int *flag_adj)
{
  int violation, cycle = 0;
  int j, ja, jb, n;

  do
  {
    if(++cycle > 50) break;

    Set_RK_Interval_Length ();

    Set_Mag_Lens_Field ();
  
    Set_Ele_Lens_Field ();

    violation = 0;
    if(InputData[AI]->column.nleb > 0) Check_Field_For_Each_Element(1, InputData[AI]->lfield.b, &violation);
    if(InputData[AI]->column.nlev > 0) Check_Field_For_Each_Element(2, InputData[AI]->lfield.va, &violation);

    if(violation)
    {
     InputData[AI]->Free_AberCOM_Memory(2);

     InputData[AI]->Allocate_Memory_of_AberCOM(2);

     *flag_adj = 1;
    }
  }
  while (violation != 0);

  //  reset the number of intervals of each field region for output

  for(n=1; n <= InputData[AI]->region.num; ++n)
  {
    for(j=1; j <= InputData[AI]->column.nj; ++j)
     if( fabs(InputData[AI]->rays.z[j]-InputData[AI]->region.za[n]) <= InputData[AI]->rays.h_min*1.e-4 ) ja = j;
     else if( fabs(InputData[AI]->rays.z[j]-InputData[AI]->region.zb[n]) <= InputData[AI]->rays.h_min*1.e-4 ) jb = j;

    InputData[AI]->region.interval[n] = jb - ja;
  }

  //  reset the ref. number of int. iamges and aperture to zero

  for(j=1; j <= InputData[AI]->focus.mcr; ++j) InputData[AI]->aux.j_zc[j] = 0;
  InputData[AI]->aux.j_ap = 0;
}
//---------------------------------------------------------------------------
void Check_Field_For_Each_Element(int lens_type, double f[], int *violation)
{
  int    *flag;
  int    j, k, nj0;
  double f1, f2, f_mark, df;
  double *z0;

  flag = new int[InputData[AI]->column.nj+1];
  z0   = new double[InputData[AI]->column.nj+1];

  for (j = 1; j <= InputData[AI]->column.nj; ++j) flag[j] = 0;

  // find the maximum field value

  if(lens_type == 1)
  {
   f_mark = 0.0;
   for (j = 1; j <= InputData[AI]->column.nj; ++j)
   if (f_mark < fabs(f[j])) f_mark = fabs(f[j]);
  }

  // check if df is greater than InputData[AI]->column.df of bmax, and set flag to 1

  nj0 = 0;
  for (j = 1; j < InputData[AI]->column.nj; j += 2)
  {
    if(lens_type == 2)
    {
     f1 = fabs(f[j]);
     f2 = fabs(f[j+2]);
     f_mark = (f1 < f2) ? f1 : f2;
    }

    df = fabs(f[j+2]-f[j]);

    if (df > InputData[AI]->focus.df*f_mark)
    {
      *violation = 1;
      flag[j] = 1;
      nj0 += 2;
    }
  }

  // reset InputData[AI]->rays.z and InputData[AI]->column.nj by halving the interval where flag = 1

  if (nj0 > 0)
  {
//     for (j=1; j <= InputData[AI]->column.nj; ++j)
//      fprintf(res_file, "before  j = %d   InputData[AI]->rays.z = %f  flag = %d\n",
//       j, InputData[AI]->rays.z[j]*1.e3, flag[j]);

     for (j = 1; j <= InputData[AI]->column.nj; ++j) z0[j] = InputData[AI]->rays.z[j];

     delete[] InputData[AI]->rays.z;
     delete[] InputData[AI]->rays.zm;

     InputData[AI]->rays.z   = new double[InputData[AI]->column.nj+nj0+1];
     InputData[AI]->rays.zm  = new double[InputData[AI]->column.nj+nj0+1];

     k = 0;
     for (j = 1; j < InputData[AI]->column.nj; j += 2)
     {
       if (flag[j] > 0)
       {
         InputData[AI]->rays.z[k+1] = z0[j];
         InputData[AI]->rays.z[k+2] = 0.5*(z0[j]+z0[j+1]);
         InputData[AI]->rays.z[k+3] = z0[j+1];
         InputData[AI]->rays.z[k+4] = 0.5*(z0[j+1]+z0[j+2]);
         k += 4;
       }
       else
       {
         InputData[AI]->rays.z[k+1] = z0[j];
         InputData[AI]->rays.z[k+2] = z0[j+1];
         k += 2;
       }
     }
     InputData[AI]->rays.z[InputData[AI]->column.nj+nj0] = z0[InputData[AI]->column.nj];

     InputData[AI]->column.nj += nj0;
     InputData[AI]->column.nj3 = 3*InputData[AI]->column.nj;

//     for (j=1; j <= InputData[AI]->column.nj; ++j)
//      fprintf(res_file, "after   j = %d    InputData[AI]->rays.z = %f\n", j, InputData[AI]->rays.z[j]*1.e3);

     //  set zm = z coordinates for mid-points

     for (j = 1; j < InputData[AI]->column.nj; ++j) InputData[AI]->rays.zm[j] = 0.5*(InputData[AI]->rays.z[j]+InputData[AI]->rays.z[j+1]);
     InputData[AI]->rays.zm[InputData[AI]->column.nj] = InputData[AI]->rays.z[InputData[AI]->column.nj];

  }

  delete[] flag;
  delete[] z0;
}
//---------------------------------------------------------------------------
void Find_Image_Planes()
{
  int    n_count = 0, image_not_found = 1, flag_adj = 0;
  double zb_ini;
  int    key;
  int FS=0;

  //  initialize zb_ini and InputData[AI]->focus.zia = InputData[AI]->zoi.zb

  zb_ini = InputData[AI]->focus.zia = InputData[AI]->zoi.zb;

  InputData[AI]->ListBox1->Items->Add("Finding Image Plane(s)...");
  InputData[AI]->ListBox1->Update();

  do
  {
   if(++n_count == 100)
   {
        Compute_M_and_Theta();

        Compute_Complex_Rays_Wa_and_Wb();

        Plot_Field_and_Rays(InputData[AI]->Image2, "Paraxial Focusing Ray", 6, 1, FS);


        InputData[AI]->Panel2->Caption = "FOCUS_RAY";
        InputData[AI]->Panel2->Visible = true;

        InputData[AI]->ScrollBox2->Visible = true;
        InputData[AI]->Panel2->Visible = true;

        InputData[AI]->ListBox1->Items->Add("IMAGE PLANE cannot be found");
        throw Exception (": IMAGE PLANE cannot be found");
   }

   Divide_Column_Into_Field_Regions();

   Reset_Number_Of_Intervals();

   //  if InputData[AI]->column.df > 0, adjust intervals between zo and zi
   //  to make change of flux density or potential less than InputData[AI]->column.df

   if(InputData[AI]->focus.df > 0.0) Adjust_Integration_Intervals(&flag_adj);
   else Set_RK_Interval_Length();

   //  set the initial focusing field distributions

   Set_Mag_and_Elec_Lens_Fields();


   //  compute initial paraxial rays

   Compute_Rays_Ra_and_Rb();

   Find_Z_Positions_Of_Ray_Ra_Crossing_Axis();


   if(InputData[AI]->focus.mcr == 0)
    Locate_A_Possible_Real_Image_Plane (&image_not_found, zb_ini, 1);
   else
    Locate_Intermediate_And_Final_Image_Planes (&image_not_found, zb_ini, 1);

  } while (image_not_found);

  Compute_Rays_Ra_and_Rb();

  Compute_M_and_Theta();

  Compute_Complex_Rays_Wa_and_Wb();

  if(InputData[AI]->focus.mcr > 1)
  {
        IntImageForm = new TNewImageForm(Application, 1);
        IntImageForm->ShowModal();
  }
  else
    InputData[AI]->focus.mcr_new = 1;    // set default mcr_new = 1


  if(InputData[AI]->focus.mcr_new < InputData[AI]->focus.mcr)
  {
    InputData[AI]->focus.mcr = InputData[AI]->focus.mcr_new;

    Finalise_Chosen_Image_Plane ();
  }

  InputData[AI]->FocusStatus = "OK";

  OpticsAber->UpTo3rdOrder->Enabled = true;

  Compute_Deflection_Rays ();

  Modify_Paraxial_Rays_for_Aperture_Case (InputData[AI]->rays.wb);
  Modify_Paraxial_Rays_for_Aperture_Case (InputData[AI]->rays.wm);
  Modify_Paraxial_Rays_for_Aperture_Case (InputData[AI]->rays.ws);
  Modify_Paraxial_Rays_for_Aperture_Case (InputData[AI]->rays.wt);

  Modify_Rb_Ray_for_Aperture_Case ();

  Compute_Deflection_Properties();

  Plot_Field_and_Rays(InputData[AI]->Image2, "Paraxial Focusing Ray", 6, 1, FS);

  InputData[AI]->Panel2->Caption = "FOCUS_RAY";
  InputData[AI]->Panel2->Visible = true;
}
//---------------------------------------------------------------------------
void Find_Z_Positions_Of_Ray_Ra_Crossing_Axis ()
{
  int j, m;

  //  initialize the number of image planes InputData[AI]->focus.mcr = 0

  InputData[AI]->focus.mcr = 0;

  //  initialize the z positions of ray ra(z) = 0.

  for(j=2; j <= InputData[AI]->column.nj; ++j)
   if( fabs(InputData[AI]->rays.ra[j]) <= 1.e-4*InputData[AI]->rays.h_min )
   {
    InputData[AI]->focus.zcr[++InputData[AI]->focus.mcr] = InputData[AI]->rays.z[j];
    continue;
   }
   else if( j < InputData[AI]->column.nj && fabs(InputData[AI]->rays.ra[j+1]) > 1.e-4*InputData[AI]->rays.h_min )
   {
    if( InputData[AI]->rays.ra[j]*InputData[AI]->rays.ra[j+1] > 0.0 ) continue;

    if( InputData[AI]->rays.ra[j]*InputData[AI]->rays.ra[j+1] < 0.0 )
    {
     InputData[AI]->focus.zcr[++InputData[AI]->focus.mcr] = Set_Z_Where_Ra_Equal_To_Zero (j, InputData[AI]->rays.ra);
    }
   }

   // for the case of asymptotic object, ingore the first crossover

   if ( InputData[AI]->type.nasymp_ob && InputData[AI]->region.za[1] < InputData[AI]->focus.zoa)
   {
        --InputData[AI]->focus.mcr;
        for (m = 1; m <= InputData[AI]->focus.mcr; ++m)
        InputData[AI]->focus.zcr[m] = InputData[AI]->focus.zcr[m+1];
   }
}
//---------------------------------------------------------------------------
double Set_Z_Where_Ra_Equal_To_Zero (int j, double ra[])

{
  int   j1, j2, j3, j4, ray_on_axis;
  double ra1, ra2, ra3, ra4, z1, z2, z3, z4;
  double f12_1, f23_1, f34_1, f123_2, f234_2, f1234_3, zc_ra_0;

  if( j+2 <= InputData[AI]->column.nj)
  { 
   j1 = j-1;
   j2 = j  ;
   j3 = j+1;
   j4 = j+2;
  }
  else
  {
   j1 = j-2;
   j2 = j-1;
   j3 = j;
   j4 = j+1;
  }

  ra1 = ra[j1];
  ra2 = ra[j2];
  ra3 = ra[j3];
  ra4 = ra[j4];

  z1 = InputData[AI]->rays.z[j1];
  z2 = InputData[AI]->rays.z[j2];
  z3 = InputData[AI]->rays.z[j3];
  z4 = InputData[AI]->rays.z[j4];

  ray_on_axis =   fabs(ra1-ra2) <= 1.0e-4*InputData[AI]->rays.h_min
               || fabs(ra2-ra3) <= 1.0e-4*InputData[AI]->rays.h_min
               || fabs(ra3-ra4) <= 1.0e-4*InputData[AI]->rays.h_min;

  if(ray_on_axis)
  {
   zc_ra_0 = z1;
   return zc_ra_0;
  }

  f12_1 = (z1-z2)/(ra1-ra2);
  f23_1 = (z2-z3)/(ra2-ra3);
  f34_1 = (z3-z4)/(ra3-ra4);

  f123_2 = (f12_1-f23_1)/(ra1-ra3);
  f234_2 = (f23_1-f34_1)/(ra2-ra4);

  f1234_3= (f123_2-f234_2)/(ra1-ra4);

  zc_ra_0 = z1 + (0.0-ra1)*f12_1
               + (0.0-ra1)*(0.0-ra2)*f123_2
               + (0.0-ra1)*(0.0-ra2)*(0.0-ra3)*f1234_3;

  return zc_ra_0;
}
//---------------------------------------------------------------------------
void Locate_A_Possible_Real_Image_Plane
 (int *image_not_found, double zb_ini, int kd)
{
  int    focus_after_zb;
  double zi_final, rai, ra1i;
  int    key;
  int FS=0;

  rai =  InputData[AI]->rays.ra [InputData[AI]->column.nj];
  ra1i = InputData[AI]->rays.ra1[InputData[AI]->column.nj];
  focus_after_zb = ( fabs(rai) > 1.e-4*InputData[AI]->rays.h_min && rai*ra1i < 0.0) ? 1 : 0;

  if( !focus_after_zb )
  {
   InputData[AI]->focus.zia = InputData[AI]->zoi.zb;

   if(kd == 1)
   {
        Compute_M_and_Theta();

        Compute_Complex_Rays_Wa_and_Wb();

        Plot_Field_and_Rays(InputData[AI]->Image2, "Paraxial Focusing Ray", 6, 1, FS);

        InputData[AI]->Panel2->Caption = "FOCUS_RAY";
        InputData[AI]->Panel2->Visible = true;

        InputData[AI]->ListBox1->Items->Add("The given Lens Strengths are too week, no real image can be obtained");
        throw Exception (": The given Lens Strengths are too week, no real image can be obtained");
   }
  }
  else
  {
   zi_final = InputData[AI]->zoi.zb - InputData[AI]->rays.ra[InputData[AI]->column.nj] / InputData[AI]->rays.ra1[InputData[AI]->column.nj];

   InputData[AI]->focus.zcr[++InputData[AI]->focus.mcr] = zi_final;

   if( fabs(zi_final - InputData[AI]->focus.zia) <= 1.e-4*InputData[AI]->rays.h_min)
   {
    *image_not_found = 0;

    if(kd == 1)
    {
        InputData[AI]->ListBox1->Items->Add
        ("The final image plane is found to be at:  zi (mm) = " + String(InputData[AI]->focus.zia*1.e3));
        InputData[AI]->ListBox1->Update();
    }
   }
   else
   {
    InputData[AI]->zoi.zb = (zb_ini > zi_final) ? zi_final : zb_ini;

    InputData[AI]->focus.zia = zi_final;
   }
  }
}
//---------------------------------------------------------------------------
void Locate_Intermediate_And_Final_Image_Planes
 (int *image_not_found, double zb_ini, int kd)
{
  int i;
  int  focus_after_zb;
  double zi_final, rai, ra1i;

  rai =  InputData[AI]->rays.ra [InputData[AI]->column.nj];
  ra1i = InputData[AI]->rays.ra1[InputData[AI]->column.nj];
  focus_after_zb = ( fabs(rai) > 1.e-4*InputData[AI]->rays.h_min && rai*ra1i < 0.0) ? 1 : 0;

  if(focus_after_zb)
  {
   zi_final = InputData[AI]->zoi.zb - InputData[AI]->rays.ra[InputData[AI]->column.nj] / InputData[AI]->rays.ra1[InputData[AI]->column.nj];

   InputData[AI]->focus.zcr[++InputData[AI]->focus.mcr] = zi_final;
  }
  else
   zi_final = InputData[AI]->focus.zcr[InputData[AI]->focus.mcr];


  if( fabs(zi_final - InputData[AI]->focus.zia) <= 1.e-4*InputData[AI]->rays.h_min)
  {
   *image_not_found = 0;

   if(focus_after_zb)
   {
     if(kd == 1)
     {
        InputData[AI]->ListBox1->Items->Add
        ("The final image plane is found to be at:  zi (mm) = " + String(InputData[AI]->focus.zcr[InputData[AI]->focus.mcr]*1.e3));
        InputData[AI]->ListBox1->Update();

        if(InputData[AI]->focus.mcr > 1) Display_Positions_Of_Inter_Images();
     }
   }
   else
   {
    if(kd == 1)
    {
       InputData[AI]->ListBox1->Items->Add
        ("No real image beyond the field boundary:  zb (mm) = " +String(zb_ini*1.e3));
       InputData[AI]->ListBox1->Items->Add
        ("The final image plane is found to be at:  zi (mm) = " +String(InputData[AI]->focus.zcr[InputData[AI]->focus.mcr]*1.e3));

       InputData[AI]->ListBox1->Update();

        if(InputData[AI]->focus.mcr > 1) Display_Positions_Of_Inter_Images();
    }
   }
  }
  else
  {
   InputData[AI]->zoi.zb = (zb_ini > zi_final) ? zi_final : zb_ini;

   InputData[AI]->focus.zia = zi_final;
  }
}
//---------------------------------------------------------------------------
void Display_Positions_Of_Inter_Images()
{
  int i;

  if(InputData[AI]->focus.mcr-1 == 1)
        InputData[AI]->ListBox1->Items->Add
        ("1 intermediate image plane is also found at:");
  else
        InputData[AI]->ListBox1->Items->Add
        (IntToStr(InputData[AI]->focus.mcr-1)+" intermediate image plane is also found at:");

  InputData[AI]->ListBox1->Update();

  for(i=1; i <= InputData[AI]->focus.mcr-1; ++i)
        InputData[AI]->ListBox1->Items->Add
        ("  zi_"+IntToStr(i)+" (mm) = " + String(InputData[AI]->focus.zcr[i]*1.e3));

  InputData[AI]->ListBox1->Update();
}
//---------------------------------------------------------------------------
void Finalise_Chosen_Image_Plane ()
{
  int n_count = 0, image_not_found = 1, flag_adj = 0;
  double zb_ini;

  InputData[AI]->ListBox1->Items->Add
  ("Fine tuning the position of chosen image plane ...");

  zb_ini = InputData[AI]->focus.zia = InputData[AI]->focus.zcr[InputData[AI]->focus.mcr];

  do
  {
   if(++n_count == 100)
   {
        InputData[AI]->ListBox1->Items->Add("IMAGE PLANE cannot be foundd");
        throw Exception (": IMAGE PLANE cannot be found");
   }

   Divide_Column_Into_Field_Regions();

   Reset_Number_Of_Intervals();

   //  if InputData[AI]->column.df > 0, adjust intervals between zo and zi
   //  to make change of flux density or potential less than InputData[AI]->column.df

   if(InputData[AI]->focus.df > 0.0) Adjust_Integration_Intervals(&flag_adj);
   else Set_RK_Interval_Length();

   //  set the initial focusing field distributions

   Set_Mag_and_Elec_Lens_Fields();

   //  compute initial paraxial rays

   Compute_Rays_Ra_and_Rb();

   Find_Z_Positions_Of_Ray_Ra_Crossing_Axis ();


   if(InputData[AI]->focus.mcr == 0)
    Locate_A_Possible_Real_Image_Plane (&image_not_found, zb_ini, 0);
   else
    Locate_Intermediate_And_Final_Image_Planes (&image_not_found, zb_ini, 0);

  } while (image_not_found);

  InputData[AI]->ListBox1->Items->Add
  ("The final image plane is located at:  zi (mm) = "+ String(InputData[AI]->focus.zia*1.e3));


  Compute_Rays_Ra_and_Rb();

  Compute_M_and_Theta();

  Compute_Complex_Rays_Wa_and_Wb();
}

//---------------------------------------------------------------------------
void Set_Mag_and_Elec_Lens_Fields ()
{
    int j, cycle, negative_va;
    String message;

    Set_Mag_Lens_Field ();

    Set_Ele_Lens_Field ();


    //  check if axial potential becomes zero or nagetive
    //  due to beam focus scheme

    if(InputData[AI]->column.nlev > 0)
    {
        cycle = 0;
        do
        {
            ++cycle;
            negative_va = 0;

            for(j=1; j <= InputData[AI]->column.nj; ++j)
            if(InputData[AI]->lfield.va[j] <= 0.0)
            {
                negative_va = 1;
                break;
            }

            if( !negative_va ) break;

            if( ++cycle > 50
            || (negative_va && InputData[AI]->FocusStatus == "Manual") )
            {
                message = ": The axial potential Va(z) becomes zero or negative ";
                message += "due to some NEGATIVE Electrode Potentials.  The initial ";
                message += "lens potentials need to be changed";
                break;
            }

            Apply_Electrode_Potential_Constraints (j);

            Set_Ele_Lens_Field ();

        } while( negative_va );

        if( negative_va )
        {
                InputData[AI]->ListBox1->Items->Add("The axial potential Va(z) becomes zero or negative");
                throw Exception(message);
        }
    }


    //  reset electrostatic and magnetic fields to EXACT zero
    //  at the both ends of their field regions, if their field regions
    //  do not cover the object or image planes

//    if(InputData[AI]->focus.mcr > 0)
//    {
//        if(InputData[AI]->zoi.za-InputData[AI]->focus.zoa > 1.0e-4*InputData[AI]->rays.h_min)
//            InputData[AI]->lfield.va1[1] = InputData[AI]->lfield.b[1] = 0.0;
//        if( InputData[AI]->focus.zia-InputData[AI]->zoi.zb > 1.e-4*InputData[AI]->rays.h_min )
//            InputData[AI]->lfield.va1[InputData[AI]->column.nj] = InputData[AI]->lfield.b[InputData[AI]->column.nj] = 0.0;
//    }
}

//---------------------------------------------------------------------------
void Set_Mag_Lens_Field ()
{
    int    j, n, nb;
    double *z0, *b0;

    //  initialize pointers

    z0 = b0 = 0;

    //  initialize b[] = b1[] = b2[] = b3[] = 0

    for(j=1; j <= InputData[AI]->column.nj; ++j)
    {
        InputData[AI]->lfield.b[j] = InputData[AI]->lfield.b1[j] = InputData[AI]->lfield.b2[j] = InputData[AI]->lfield.b3[j] = 0.;
        InputData[AI]->lfield.bm[j] = 0.;
    }

    //  if there is no magnetic lens (InputData[AI]->column.nleb = 0), return

    if(InputData[AI]->column.nleb == 0) return;


    //  do loop for each magnetic lens

    for(n=1; n <= InputData[AI]->column.nleb; ++n)
    {
        nb =  InputData[AI]->mlens[n].Get_nb();
        z0 = new double[nb+1];
        b0 = new double[nb+1];

         InputData[AI]->mlens[n].Set_B_To_Position(z0, b0);


        //  interpolate field distribution and its derivative at the specified
        //  values of z, and add the results to overall distributions

        Quintic_Interpolate(z0, b0, nb, InputData[AI]->rays.z, InputData[AI]->aux.bb,
        InputData[AI]->aux.bb1, InputData[AI]->aux.bb2, InputData[AI]->aux.bb3, InputData[AI]->aux.bb4, 1, InputData[AI]->column.nj, 0);

        //  interpolate field distribution and its derivative at the specified
        //  mid-points, zm, and add the results to overall distributions

        Quintic_Interpolate(z0, b0, nb, InputData[AI]->rays.zm, InputData[AI]->aux.bm,
        InputData[AI]->aux.bm1, InputData[AI]->aux.bm2, InputData[AI]->aux.bm3, InputData[AI]->aux.bm4, 1, InputData[AI]->column.nj, 0);

        for(j=1; j <= InputData[AI]->column.nj; ++j)
        {
            InputData[AI]->lfield.b [j] += InputData[AI]->aux.bb [j];
            InputData[AI]->lfield.b1[j] += InputData[AI]->aux.bb1[j];
            InputData[AI]->lfield.b2[j] += InputData[AI]->aux.bb2[j];
            InputData[AI]->lfield.b3[j] += InputData[AI]->aux.bb3[j];

            InputData[AI]->lfield.bm[j] += InputData[AI]->aux.bm [j];
        }

        delete[] z0;
        delete[] b0;
    }
}
//---------------------------------------------------------------------------
void Set_Ele_Lens_Field ()
{
    int    j, k, n, nv, nelec;
    int    j1[21], j2[21];
    double zs, ze, z_start[21], z_end[21];

    int    overlap, region_overlap, j1_overlap[21], j2_overlap[21];
    double va_off_set[21];

    double *vele;
    double *z0, *v0;
    String message;

    //  initialize pointers

    vele = z0 = v0 = 0;

    //  initialize the number of regions where the electrostat fields
    //  between two ele. lenses are SLIGHTLY overlapped

    region_overlap = 0;


    //  initialize ref. numbers of each lens field range:
    //  j1[0] and j2[0] = 0

    j1[0] = j2[0] = 0;


    //  initialize va[] = va0, and va1[] = va2[] = va3[] = va4[] = 0

    for(j=1; j <= InputData[AI]->column.nj; ++j)
    {
        InputData[AI]->lfield.va[j] = InputData[AI]->focus.va0;
        InputData[AI]->lfield.va1[j]= InputData[AI]->lfield.va2[j] = 0.;
        InputData[AI]->lfield.va3[j]= InputData[AI]->lfield.va4[j] = 0.;

        InputData[AI]->lfield.vm [j] = InputData[AI]->focus.va0;
        InputData[AI]->lfield.vm1[j] = 0.;
    }


    //  if there is no electrostatic lens, set the potentials at the
    //  object and image planes, and return

    if(InputData[AI]->column.nlev == 0)
    {
        InputData[AI]->aux.v_object = InputData[AI]->lfield.va[1];
        InputData[AI]->aux.v_image  = InputData[AI]->lfield.va[InputData[AI]->column.nj];
        return;
    }


    //  ***** if there are elec. lens(es), do the following steps *****

    //  (1) check if there is any potential difference ( > 0.001 Volts)
    //      between any two adjcent electrostatic lenses

    if(InputData[AI]->column.nlev > 1)
        for(n=1; n <= InputData[AI]->column.nlev; ++n)
             InputData[AI]->elens[n].Check_Real_V_At_Ends(n);

    //  (2) initialize va[], va1[], va2[], va3[] and va4[] to zero

    for(j=1; j <=   InputData[AI]->column.nj; ++j)
    {
        InputData[AI]->lfield.va [j] = InputData[AI]->lfield.va1[j] = InputData[AI]->lfield.va2[j] =
        InputData[AI]->lfield.va3[j] = InputData[AI]->lfield.va4[j] = 0.0;

        InputData[AI]->lfield.vm [j] = InputData[AI]->lfield.vm1[j] = 0.;
    }


    //  (3) do loop for each lens:

    for(n=1; n <=   InputData[AI]->column.nlev; ++n)
    {
        //  (3a) get number of unitV on axis and number of electrodes
        //       for lens n

        nv    =  InputData[AI]->elens[n].Get_nv();
        nelec =  InputData[AI]->elens[n].Get_nelec();

        //  (3b) check if lens fields are overlapped

         InputData[AI]->elens[n].Set_Field_Range_Of_Ele_Lens(&zs, &ze);

        z_start[n] = zs;
        z_end  [n] = ze;

        if( n >= 2 && z_end[n-1] > z_start[n] )
        {
           overlap =   InputData[AI]->elens[n-1].Check_Ele_Lenses_Overlap(z_start[n], 1)
                    +  InputData[AI]->elens[n  ].Check_Ele_Lenses_Overlap(z_end[n-1], 2);

            if( overlap == 0 )

            //  In the case, the fields between two electrostatic lenses
            //  are SLIGHTLY overlapped.  ABER will carry out the
            //  computation to the end

            //  initialize potential off-set in the field-overlap region

            va_off_set[++region_overlap] = 0.0;

            else
            {
                message = ": Electrostatic lenses "
                     + IntToStr(n-1) + " and " + IntToStr(n)
                     + " fields are overlapped";

                OpticsAber->Aber_FocusMessage = message;
                InputData[AI]->ListBox1->Items->Add(message);
                throw Exception(message);
            }
        }

        //  (3c) get ref. number j1 and j2 for lens n's field

        Get_Ref_Number_Of_Field_Range (zs, ze, &j1[n], &j2[n]);

        if(j1[n]+j2[n] == 0) continue;


        //  allocate memory for z0 and v0

        z0 = new double[nv+1];
        v0 = new double[nv+1];


        //  (3d) do loop for each unit potential distribution of lens n

        for(k=1; k <= nelec; ++k)
        {
             InputData[AI]->elens[n].Set_unitV_To_Position(k, z0, v0);


            //  interpolate potential distribution and its derivatives at the specified
            //  values of z, and store these values into arrays InputData[AI]->aux.v[], InputData[AI]->aux.v1[],
            //  InputData[AI]->aux.v2[], InputData[AI]->aux.v3[] and InputData[AI]->aux.v4[]

            Quintic_Interpolate( z0, v0, nv, InputData[AI]->rays.z, InputData[AI]->aux.bb,
            InputData[AI]->aux.bb1, InputData[AI]->aux.bb2, InputData[AI]->aux.bb3, InputData[AI]->aux.bb4, 1, InputData[AI]->column.nj, 1);

            //  interpolate potential distribution and its derivatives at the specified
            //  mid-points of zm, and store these values into arrays InputData[AI]->aux.vm[], InputData[AI]->aux.vm1[]

            Quintic_Interpolate( z0, v0, nv, InputData[AI]->rays.zm, InputData[AI]->aux.bm,
            InputData[AI]->aux.bm1, InputData[AI]->aux.bm2, InputData[AI]->aux.bm3, InputData[AI]->aux.bm4, 1, InputData[AI]->column.nj, 1);

            for(j=1; j<=   InputData[AI]->column.nj; ++j)
            {
                InputData[AI]->aux.v[k][j]  = InputData[AI]->aux.bb[j];
                InputData[AI]->aux.v1[k][j] = InputData[AI]->aux.bb1[j];
                InputData[AI]->aux.v2[k][j] = InputData[AI]->aux.bb2[j];
                InputData[AI]->aux.v3[k][j] = InputData[AI]->aux.bb3[j];
                InputData[AI]->aux.v4[k][j] = InputData[AI]->aux.bb4[j];

                InputData[AI]->aux.vm[k][j] = InputData[AI]->aux.bm[j];
                InputData[AI]->aux.vm1[k][j]= InputData[AI]->aux.bm1[j];
            }
        }

        //  get electrode potentials of lens n

        vele = new double[nelec+1];
        for(k=1; k <= nelec; ++k) vele[k] =  InputData[AI]->elens[n].Get_vele(k);

        //  set real va[j], va1[j], va2[j], va3[j] and va4[j] of lens n
        //  in its field region, for the given electrode potentials

        for(j=j1[n]; j <= j2[n]; ++j)
        {
            if(n > 1 && j1[n] < j2[n-1] && va_off_set[region_overlap] == 0.0)
            {
                //  if the fields of lenses n and n-1 are overlapped,
                //  set the ref. numbers j1_overlap[] and j2_overlap[] to indentify
                //  the z range of the field-overlap region, and set the potential
                //  off-set va_off_set[] in this region

                j1_overlap[region_overlap] = j1[n];
                j2_overlap[region_overlap] = j2[n-1];
                va_off_set[region_overlap] = InputData[AI]->lfield.va[j2[n-1]];
            }

            if(n > 1 && j1[n] >= j2[n-1])
            {
                //  if the fields of lenses n and n-1 are not overlapped,
                //  reset the potential and its derivatives of lens n BACK to zero
                //  in its field region

                InputData[AI]->lfield.va [j] =
                InputData[AI]->lfield.va1[j] =
                InputData[AI]->lfield.va2[j] =
                InputData[AI]->lfield.va3[j] =
                InputData[AI]->lfield.va4[j] = 0.;

                InputData[AI]->lfield.vm [j] = InputData[AI]->lfield.vm1[j] = 0.0;
            }
            if(n > 1 && j1[n] < j2[n-1] && j > j2[n-1])
            {
                //  if the fields of lenses n and n-1 are overlapped,
                //  reset the potential and its derivatives of lens n BACK to zero
                //  in the part of its field region, which is not overlapped with
                //  the field of lens n-1

                InputData[AI]->lfield.va [j] =
                InputData[AI]->lfield.va1[j] =
                InputData[AI]->lfield.va2[j] =
                InputData[AI]->lfield.va3[j] =
                InputData[AI]->lfield.va4[j] = 0.;

                InputData[AI]->lfield.vm [j] = InputData[AI]->lfield.vm1[j] = 0.0;
            }


            //  calculate the real potential and its derivatives of lens n

            for(k=1; k <= nelec; ++k)
            {
                InputData[AI]->lfield.va [j] +=   vele[k]*InputData[AI]->aux.v [k][j];
                InputData[AI]->lfield.va1[j] +=   vele[k]*InputData[AI]->aux.v1[k][j];
                InputData[AI]->lfield.va2[j] +=   vele[k]*InputData[AI]->aux.v2[k][j];
                InputData[AI]->lfield.va3[j] +=   vele[k]*InputData[AI]->aux.v3[k][j];
                InputData[AI]->lfield.va4[j] +=   vele[k]*InputData[AI]->aux.v4[k][j];

                InputData[AI]->lfield.vm [j] +=   vele[k]*InputData[AI]->aux.vm [k][j];
                InputData[AI]->lfield.vm1[j] +=   vele[k]*InputData[AI]->aux.vm1[k][j];
            }
            InputData[AI]->lfield.va1[j] /= InputData[AI]->lfield.va[j];
            InputData[AI]->lfield.va2[j] /= InputData[AI]->lfield.va[j];
            InputData[AI]->lfield.va3[j] /= InputData[AI]->lfield.va[j];
            InputData[AI]->lfield.va4[j] /= InputData[AI]->lfield.va[j];

            InputData[AI]->lfield.vm1[j] /= InputData[AI]->lfield.vm[j];
        }

        //  set the potential of the drift region between lenses n and n-1
        //  equal to the potentail of the left-hand side end of lens n,
        //  and the derivatives to zero

        for(j=j2[n-1]+1; j < j1[n]; ++j)
        {
            InputData[AI]->lfield.va[j]  = InputData[AI]->lfield.va[j1[n]];
            InputData[AI]->lfield.va1[j] = InputData[AI]->lfield.va2[j] = InputData[AI]->lfield.va3[j] = InputData[AI]->lfield.va4[j] = 0.;
        }

        for(j=j2[n-1]; j < j1[n]; ++j)
        {
            InputData[AI]->lfield.vm [j] = InputData[AI]->lfield.va[j1[n]];
            InputData[AI]->lfield.vm1[j] = 0.0;
        }

        //  set the potential of the region between lens n and right-hand side
        //  boundary of whole field region equal to the potentail of the right-hand
        //  side end of lens n, and the derivatives to zero

        for(j=j2[n]+1; j <=   InputData[AI]->column.nj; ++j)
        {
            InputData[AI]->lfield.va[j]  = InputData[AI]->lfield.va[j2[n]];
            InputData[AI]->lfield.va1[j] = InputData[AI]->lfield.va2[j] = InputData[AI]->lfield.va3[j] = InputData[AI]->lfield.va4[j] = 0.;
        }

        for(j=j2[n]; j <= InputData[AI]->column.nj; ++j)
        {
            InputData[AI]->lfield.vm[j] = InputData[AI]->lfield.va[j2[n]];
            InputData[AI]->lfield.vm1[j]= 0.0;
        }

        delete[] vele;
        delete[] z0;
        delete[] v0;
    }

    //  reset the overall axial potential distribution, by substracting the
    //  off_set of potential in the field-overlap (SLIGHTLY) InputData[AI]->region.

    if(region_overlap > 0)
        for(n=1; n <= region_overlap; ++n)
            for(j=j1_overlap[n]; j <= j2_overlap[n]; ++j)
                InputData[AI]->lfield.va[j] -= va_off_set[n];

    //  set the potential distribution at the object and image planes

    InputData[AI]->aux.v_object = InputData[AI]->lfield.va[1];
    InputData[AI]->aux.v_image  = InputData[AI]->lfield.va[  InputData[AI]->column.nj];
}
//---------------------------------------------------------------------------
void Get_Ref_Number_Of_Field_Range
    (double zs, double ze, int* j1, int* j2)
{
    int j;
    
    if( zs >= InputData[AI]->rays.z[InputData[AI]->column.nj] || ze <= InputData[AI]->rays.z[1])
    {
        //  if the field is outside focusing region,
        //  it is not considered in the computation

        *j1 = *j2 = 0;
        return;
    }
    else
    {
        //  set j1 and j2 for field range

        *j1 = 1;
        *j2 = InputData[AI]->column.nj;

        if( zs > InputData[AI]->rays.z[1] )
            for(j=1; j <= InputData[AI]->column.nj; ++j)
                if( zs > InputData[AI]->rays.z[j] ) continue;
                else if( fabs(zs - InputData[AI]->rays.z[j]) <= 1.e-12 )
                {
                    *j1 = j;
                    break;
                }
                else
                {
                    *j1 = j-1;
                    break;
                }


        if( ze < InputData[AI]->rays.z[InputData[AI]->column.nj] )
            for(j=InputData[AI]->column.nj; j >=1; --j)
                if( ze < InputData[AI]->rays.z[j]) continue;
                else if( fabs(ze-InputData[AI]->rays.z[j]) <= 1.e-12 )
                {
                    *j2 = j;
                    break;
                }
                else
                {
                    *j2 = j+1;
                    break;
                }
    }
}
//---------------------------------------------------------------------------
void  Quintic_Interpolate
    (double x[], double y[], int n, double xi[],
    double yi[], double yi1[], double yi2[], double yi3[], double yi4[],
    int nia, int nib, int flag)
{
    int i, j, k;
    double xp, h, h2, h4, y2j, y2k, y4j, y4k, a, b, c, d, dx1, dx2;
    double *y2, *y4;


    y2 = new double[n+1];
    y4 = new double[n+1];

    New_Spline_Fit(x, y, n, y2, y4);


    for (i=nia; i<=nib; ++i)
    {
        xp = xi[i];

             if (xp < x[1])  j = 0;
        else if (fabs(xp-x[n]) <= 1.0e-4*InputData[AI]->rays.h_min) j = n-1;
        else if (xp > x[n])  j = n;
        else
        {
            if (j<1)   j=1;
            if (j>=n)  j=n-1;

            while (xp >= x[j+1])  ++j;
            while (xp < x[j])     --j;
        }


        if (j==0)
        {
            yi[i] = (flag) ? y[1] : 0.0;
            yi1[i] = yi2[i] = yi3[i] = yi4[i] = 0.0;
        }

        else if (j==n)
        {
            yi[i] = (flag) ? y[n] : 0.0;
            yi1[i] = yi2[i] = yi3[i] = yi4[i] = 0.0;
        }

        else
        {
            k = j+1;

            h  = x[k] - x[j];
            h2 = h*h;
            h4 = h2*h2;

            y2j = y2[j];
            y2k = y2[k];
            y4j = y4[j];
            y4k = y4[k];

            a = y2j - y4j*h2/6.0;
            b = y2k - y4k*h2/6.0;

            c = y[j] - y4j*h4/120.0 - a*h2/6.0;
            d = y[k] - y4k*h4/120.0 - b*h2/6.0;

            dx1 = x[j+1] - xp;
            dx2 = xp - x[j];

            yi[i]  = ((y4j*dx1*dx1/20.0 + a)*dx1*dx1/6.0 + c)*dx1/h
                    + ((y4k*dx2*dx2/20.0 + b)*dx2*dx2/6.0 + d)*dx2/h;
            yi1[i] = -((y4j*dx1*dx1/12.0 + a)*dx1*dx1/2.0 + c)/h
                    +  ((y4k*dx2*dx2/12.0 + b)*dx2*dx2/2.0 + d)/h;
            yi2[i] = (y4j*dx1*dx1/6.0 + a)*dx1/h + (y4k*dx2*dx2/6.0 + b)*dx2/h;
            yi3[i] = -(y4j*dx1*dx1/2.0 + a)/h + (y4k*dx2*dx2/2.0 + b)/h;
            yi4[i] = y4j*dx1/h + y4k*dx2/h;
        }
    }

    delete[] y2;
    delete[] y4;
}
//---------------------------------------------------------------------------

//  New_Spline_Fit() for calculating the quintic spline coefficients
//  b[k], k=1,2*n for a curve specified at n points
//  by the values x[i],y[i], i=1,n,

//  for the case of zero second and fourth derivatives at the ends
//  b[1] = b[2] = b[2*n-1] = b[2*n] = 0.0,

//  using a symmetric 7-diagonal matrix inversion
//  to obtain the spline coefficients

//  x[n]   = given array of values of the independent variable x
//  y[n]   = given array of values of the dependent variable y
//  n      = given number of pairs of values of x and y

//  y2[n]  = computed array of second derivatives d2y/dx2
//  y4[n]  = computed array of fourth derivatives d4y/dx4

//  b[2*n] = computed array of quintic spline coefficients

//  h[n], a1[2*n], a2[2*n], a3[2*n], a4[2*n] are auxiliary arrays
//           used in computing the quintic spline coefficients

void  New_Spline_Fit
    (double x[], double y[], int n, double y2[], double y4[])
{
    int i, k, ka, kp;
    double hm, hi, hm3, hi3, p;
    double *h, *b, *a1, *a2, *a3, *a4;

    // allocate memory for auxiliary arrays for working storage

    h  = new double[n+1];
    b  = new double[2*n+1];
    a1 = new double[2*n+1];
    a2 = new double[2*n+1];
    a3 = new double[2*n+1];
    a4 = new double[2*n+1];


    // set interval lengths h

    for (i=1; i<n; ++i)  h[i] = x[i+1] - x[i];


    // set matrix a1-a4 and right-hand side b of symmetric matrix equation

    k = 2;
    for (i=2; i<n; ++i)
    {
        hm = h[i-1];
        hi = h[i];
        hm3 = hm*hm*hm;
        hi3 = hi*hi*hi;

        ++k;
        a1[k] = (hm3+hi3)/45.0;
        a2[k] = -(hm+hi)/3.0;
        a3[k] = hi3*7.0/360.0;
        a4[k] = -hi/6.0;
        b[k] = ( - y[i+1] + y[i])/hi + (y[i] - y[i-1])/hm;

        ++k;
        a1[k] = -(1.0/hm + 1.0/hi);
        a2[k] = -hi/6.0;
        a3[k] = 1.0/hi;
        a4[k] = 0.0;
        b[k] = 0.0;
    }


    //  solve symmetric matrix equation as=b
    //  (the solution s overwrites b)

    //  step 1 - gaussian elimination

    ka = 2*n - 5;

    for (k=3; k<=ka; ++k)
    {
        kp = k+1;
        p  = a2[k]/a1[k];
        a1[kp] -= p*a2[k];
        a2[kp] -= p*a3[k];
        a3[kp] -= p*a4[k];
        b[kp] -= p*b[k];

        kp = k+2;
        p = a3[k]/a1[k];
        a1[kp] -= p*a3[k];
        a2[kp] -= p*a4[k];
        b[kp] -= p*b[k];

        kp = k+3;
        p = a4[k]/a1[k];
        a1[kp] -= p*a4[k];
        b[kp] -= p*b[k];
    }

    k = ka+1;

    kp = k+1;
    p  = a2[k]/a1[k];
    a1[kp] -= p*a2[k];
    a2[kp] -= p*a3[k];
    b[kp] -= p*b[k];

    kp = k+2;
    p = a3[k]/a1[k];
    a1[kp] -= p*a3[k];
    b[kp] -= p*b[k];

    k = ka+2;

    kp = k+1;
    p  = a2[k]/a1[k];
    a1[kp] -= p*a2[k];
    b[kp] -= p*b[k];


    //  step 2 - backward substitution

    k = ka+3;
    b[k] /= a1[k];

    k = ka+2;
    b[k] = (b[k] - a2[k]*b[k+1]) / a1[k];

    k = ka+1;
    b[k] = (b[k] - a2[k]*b[k+1] - a3[k]*b[k+2]) / a1[k];

    for (k=ka; k>=3; --k)
        b[k] = (b[k] - a2[k]*b[k+1] - a3[k]*b[k+2] - a4[k]*b[k+3]) / a1[k];


    // insert the zero second and fourth derivative end conditions

    b[1] = b[2] = b[2*n-1] = b[2*n] = 0.0;

    // set second and fourth derivatives

    k = 0;
    for (i=1; i<=n; ++i)
    {
        y4[i] = b[++k];
        y2[i] = b[++k];
    }


    // free up the memory that was allocated for working storage

    delete[]  h;
    delete[]  b;
    delete[] a1;
    delete[] a2;
    delete[] a3;
    delete[] a4;
}
//---------------------------------------------------------------------------
void Apply_Electrode_Potential_Constraints (int j_va)
{
    int k, n, n_va;
    double z_start, z_end, dv;

    //  find the lens whose va(z) becomes zero or negative

    for(n=1; n <= InputData[AI]->column.nlev; ++n)
    {
         InputData[AI]->elens[n].Set_Field_Range_Of_Ele_Lens(&z_start, &z_end);

        if(InputData[AI]->rays.z[j_va] < z_end)
        {
            n_va = n;
            break;
        }
    }

    // reset lens' variable electrode potentials

    for(k=1; k <=  InputData[AI]->elens[n_va].Get_nelec(); ++k)
        if(  InputData[AI]->elens[n_va].Get_elvar(k) )
        {
            dv =  InputData[AI]->elens[n_va].Get_vele(k) + fabs( InputData[AI]->elens[n_va].Get_vele(k));
             InputData[AI]->elens[n_va].Set_vele(k, dv);
        }
}
//---------------------------------------------------------------------------
void  Set_RK_Interval_Length ()
{
    int j;

    //  set Runge-Kutta interval length h

    for (j=1; j <   InputData[AI]->column.nj; ++j)
        InputData[AI]->rays.h[j] = InputData[AI]->rays.z[j+1] - InputData[AI]->rays.z[j];
    InputData[AI]->rays.h[  InputData[AI]->column.nj] = InputData[AI]->rays.h[  InputData[AI]->column.nj-1];


    //  find minimum interval length h_min

    InputData[AI]->rays.h_min = 1.e10;
    for (j=1; j <=   InputData[AI]->column.nj; ++j)
        if( InputData[AI]->rays.h[j] < InputData[AI]->rays.h_min ) InputData[AI]->rays.h_min = InputData[AI]->rays.h[j];
}
//---------------------------------------------------------------------------
void  Compute_Rays_Ra_and_Rb ()
{
    double v14, va10;

    //  set initial consitions for reduced paraxial rays ra(z) and rb(z)

    v14  = sqrt( sqrt(InputData[AI]->lfield.va[1]) );

    if ( InputData[AI]->type.nasymp_ob == 0)
     va10 = ( InputData[AI]->focus.zoa < InputData[AI]->zoi.za ) ? 0.0 : InputData[AI]->lfield.va1[1];
    else
     va10 = 0.0;
    InputData[AI]->rays.ra[1]  = fabs(InputData[AI]->zoi.za-  InputData[AI]->focus.zoa)*v14;
    InputData[AI]->rays.ra1[1] = v14+0.25*fabs(InputData[AI]->zoi.za-  InputData[AI]->focus.zoa)*v14*va10;
    InputData[AI]->rays.rb[1]  = v14;
    InputData[AI]->rays.rb1[1] = 0.25*v14*va10;


    //  compute reduced paraxial rays ra(z) and rb(z)

    Compute_Lens_Paraxial_Rays (InputData[AI]->rays.ra, InputData[AI]->rays.ra1);

    Compute_Lens_Paraxial_Rays (InputData[AI]->rays.rb, InputData[AI]->rays.rb1);


    //  convert ra and rb to actual radii of electron trajectories

    Convert_Reduced_Rays_To_Real_Rays
     (InputData[AI]->rays.ra, InputData[AI]->rays.ra1, InputData[AI]->rays.rb, InputData[AI]->rays.rb1);


    //  compute the values of rays ra(z) and rb(z) at the image planes

    if(  InputData[AI]->focus.mcr > 0) Compute_Rai_Ra1i_and_Rbi ();

    //  store rb(z) for display

    for(int j=1; j <= InputData[AI]->column.nj; ++j)
    {
        InputData[AI]->rays.rb_display[j]  = InputData[AI]->rays.rb [j];
        InputData[AI]->rays.rb1_display[j] = InputData[AI]->rays.rb1[j];
    }
}
//---------------------------------------------------------------------------
void  Compute_Lens_Paraxial_Rays (double r[], double r1[])
{
    int    j, nj1;
    double c11, c21, c12, c22, c13, c23, c14, c24;
    double *ff, *ffm;

    //  allocate memory for ff[] and ffm[]

    ff  = new double[  InputData[AI]->column.nj+1];
    ffm = new double[  InputData[AI]->column.nj+1];

    nj1 =   InputData[AI]->column.nj-1;

    Compute_Focusing_Functions (ff, ffm);


    for(j=1; j <= nj1; ++j)
    {
        c11 = InputData[AI]->rays.h[j] *  r1[j];
        c21 = InputData[AI]->rays.h[j] *  r [j] * ff[j];
        c12 = InputData[AI]->rays.h[j] * (r1[j] + 0.5*c21);
        c22 = InputData[AI]->rays.h[j] * (r [j] + 0.5*c11)*ffm[j];
        c13 = InputData[AI]->rays.h[j] * (r1[j] + 0.5*c22);
        c23 = InputData[AI]->rays.h[j] * (r [j] + 0.5*c12)*ffm[j];
        c14 = InputData[AI]->rays.h[j] * (r1[j] + c23);
        c24 = InputData[AI]->rays.h[j] * (r [j] + c13)*ff[j+1];

        r[j+1] = r [j] + (c11 + c12 + c12 + c13 + c13 + c14)/6.;
        r1[j+1]= r1[j] + (c21 + c22 + c22 + c23 + c23 + c24)/6.;
    }

    delete[] ff;
    delete[] ffm;
}
//---------------------------------------------------------------------------
void  Compute_Focusing_Functions (double ff[], double ffm[])
{
    int    j;
    double a1, a2;

    //  set various constants

    a1 = -3./16.;
    a2 = -ETA/8.0;

    //  set focusing function and its mid-point value

    for(j=1; j <=   InputData[AI]->column.nj; ++j)
        ff[j] =  a1 * InputData[AI]->lfield.va1[j]*InputData[AI]->lfield.va1[j]
                +a2 * InputData[AI]->lfield.b[j]*InputData[AI]->lfield.b[j]/InputData[AI]->lfield.va[j];

    for(j=1; j <=   InputData[AI]->column.nj-1; ++j)
        ffm[j]=  a1 * InputData[AI]->lfield.vm1[j]*InputData[AI]->lfield.vm1[j]
                +a2 * InputData[AI]->lfield.bm[j]*InputData[AI]->lfield.bm[j]/InputData[AI]->lfield.vm[j];
}
//---------------------------------------------------------------------------
void  Compute_Mid_Values (double b[], double bm[])
{
    int i, n1, n2;

    //  set various constants

    n1 =   InputData[AI]->column.nj-1;
    n2 =   InputData[AI]->column.nj-2;

    //  set values of bm(1) and bm(n-1) by linear interpolation

    bm[1] =  0.5*( b[1] +b[2] );
    bm[n1] = 0.5*( b[n1]+b[  InputData[AI]->column.nj]);

    //  set values of bm(i),i=2,n-2 by cubic interpolation

    for(i=2; i <= n2; ++i)
        bm[i] = 0.0625*( 9.*(b[i]+b[i+1])-b[i-1]-b[i+2] );
}
//---------------------------------------------------------------------------
void  Convert_Reduced_Rays_To_Real_Rays
    (double ra[], double ra1[], double rb[], double rb1[])
{
  int    j;
  double vm14;


  for(j=1; j <=   InputData[AI]->column.nj; ++j)
  {
   vm14   = 1.0 / sqrt( sqrt(InputData[AI]->lfield.va[j]) );
   ra1[j] = (ra1[j]-0.25*ra[j]*InputData[AI]->lfield.va1[j]) * vm14;
   ra [j] =  ra [j]*vm14;
   rb1[j] = (rb1[j]-0.25*rb[j]*InputData[AI]->lfield.va1[j]) * vm14;
   rb [j] =  rb [j]*vm14;
  }
}
//---------------------------------------------------------------------------
void  Compute_Rai_Ra1i_and_Rbi ()
{
    int j;

    for(j=1; j <=   InputData[AI]->focus.mcr-1; ++j)
        if(InputData[AI]->aux.j_zc[j] > 0)
        {
            InputData[AI]->rays.rai [j] = InputData[AI]->rays.ra [InputData[AI]->aux.j_zc[j]];
            InputData[AI]->rays.ra1i[j] = InputData[AI]->rays.ra1[InputData[AI]->aux.j_zc[j]];
            InputData[AI]->rays.rbi [j] = InputData[AI]->rays.rb [InputData[AI]->aux.j_zc[j]];
        }
        else
        {
            InputData[AI]->rays.rai [j] = Set_Ray_Values_At_A_Given_Plane
                           (  InputData[AI]->focus.zcr[j], InputData[AI]->rays.ra);

            InputData[AI]->rays.ra1i[j] = Set_Ray_Values_At_A_Given_Plane
                           (  InputData[AI]->focus.zcr[j], InputData[AI]->rays.ra1);

            InputData[AI]->rays.rbi [j] = Set_Ray_Values_At_A_Given_Plane
                           (  InputData[AI]->focus.zcr[j], InputData[AI]->rays.rb);
        }

    InputData[AI]->rays.rai [  InputData[AI]->focus.mcr] = InputData[AI]->rays.ra [  InputData[AI]->column.nj]
                                  +InputData[AI]->rays.ra1[  InputData[AI]->column.nj]
                                  *(  InputData[AI]->focus.zia-InputData[AI]->zoi.zb);

    InputData[AI]->rays.ra1i[  InputData[AI]->focus.mcr] = InputData[AI]->rays.ra1[  InputData[AI]->column.nj];

    InputData[AI]->rays.rbi [  InputData[AI]->focus.mcr] = InputData[AI]->rays.rb [  InputData[AI]->column.nj]
                                  +InputData[AI]->rays.rb1[  InputData[AI]->column.nj]
                                  *(  InputData[AI]->focus.zia-InputData[AI]->zoi.zb);
}
//---------------------------------------------------------------------------
double  Set_Ray_Values_At_A_Given_Plane (double zp, double r[])

{
  int   j, j1, j2, j3, j4, lens_field_free;
  double x, r0, r1, r2, r3, r_zp, h_21, h_32, h_43;

  for(j=2; j <= InputData[AI]->column.nj; ++j)
  {
   if(InputData[AI]->rays.z[j] < zp) continue;

   j1 = j-2;
   j2 = j-1;
   j3 = j;
   j4 = j+1;
   break;
  }


  h_21 = fabs(InputData[AI]->rays.z[j2]-InputData[AI]->rays.z[j1]);
  h_32 = fabs(InputData[AI]->rays.z[j3]-InputData[AI]->rays.z[j2]);
  h_43 = fabs(InputData[AI]->rays.z[j4]-InputData[AI]->rays.z[j3]);

  lens_field_free =   InputData[AI]->lfield.va[j2] == InputData[AI]->lfield.va[j3]
                   && (   fabs(h_32-h_21) > InputData[AI]->rays.h_min*1.0e-3
                       || fabs(h_32-h_43) > InputData[AI]->rays.h_min*1.0e-3 );


  if(lens_field_free)
   r_zp = r[j2] + (r[j3]-r[j2])/(InputData[AI]->rays.z[j3]-InputData[AI]->rays.z[j2])*(zp-InputData[AI]->rays.z[j2]);
  else
  {
   x    = 2.*(zp-InputData[AI]->rays.z[j3]+0.5*InputData[AI]->rays.h[j3])/InputData[AI]->rays.h[j3];

   r0 = (-r[j1] + 9.*( r[j2] + r[j3]) - r[j4])/16.;
   r1 = ( r[j1] - 27.*(r[j2] - r[j3]) - r[j4])/48.;
   r2 = ( r[j1] -      r[j2] - r[j3]  + r[j4])/16.;
   r3 = (-r[j1] + 3.*( r[j2] - r[j3]) + r[j4])/48.;

   r_zp   = (r0+(r1+(r2+r3*x)*x)*x);
  }
  
  return r_zp;
}
//---------------------------------------------------------------------------
void  Compute_M_and_Theta ()
{
    int   i, j;
    double rb_zo;

    //  compute column magnifications at each intermediate image plane
    //  and the final image plane

    if(  InputData[AI]->focus.mcr > 1)
    {
        rb_zo = 1.0;
        for(i=1; i <=   InputData[AI]->focus.mcr; ++i)
        {
            InputData[AI]->parpro.mag_section[i] = InputData[AI]->rays.rbi[i]/rb_zo;
            rb_zo = InputData[AI]->rays.rbi[i];
        }
    }

    InputData[AI]->parpro.mag = InputData[AI]->rays.rbi[  InputData[AI]->focus.mcr];

    //  compute column image rotation angle due to magnetic lens field

    for(j=1; j <=   InputData[AI]->column.nj; ++j)
        InputData[AI]->aux.theta1[j] = 0.5*AK*InputData[AI]->lfield.b[j]/sqrt(InputData[AI]->lfield.va[j]);

    Integrate_A_Function
        (InputData[AI]->rays.z, InputData[AI]->aux.theta1,   InputData[AI]->column.nj, InputData[AI]->parpro.theta);

    InputData[AI]->parpro.thi = InputData[AI]->parpro.theta[  InputData[AI]->column.nj];
}
//---------------------------------------------------------------------------
void  Integrate_A_Function
    (double x[], double f[], int n, double g[])
{
    int    i;
    double h;

    //  set initial value of integral

    g[1] = 0.0;

    //  calculate integral

    for (i = 1; i < n; i+=2)
    {
        h = x[i+1] - x[i];
        g[i+1] = g[i] + (5.*f[i] + 8.*f[i+1] - f[i+2])*h/12.0;
        g[i+2] = g[i] + (   f[i] + 4.*f[i+1] + f[i+2])*h/3.0;
    }
}
//---------------------------------------------------------------------------
void  Compute_Complex_Rays_Wa_and_Wb ()
{
    int     j, j1, nj2;
    double  cost, sint;
    Complex wexp, wp1, w1;

    //  calculate b1(z) = b1(z)/sqrt(va(z)

    for(j=1; j <=   InputData[AI]->column.nj; ++j)
    {
        InputData[AI]->lfield.b1[j] /= sqrt(InputData[AI]->lfield.va[j]);
        InputData[AI]->lfield.b2[j] /= sqrt(InputData[AI]->lfield.va[j]);
        InputData[AI]->lfield.b3[j] /= sqrt(InputData[AI]->lfield.va[j]);
    }

    //  calculate complex trajectories wa(z) and wb(z)

    for(j=1; j <=   InputData[AI]->column.nj; ++j)
    {
        j1 =   InputData[AI]->column.nj+j;

        cost = cos(InputData[AI]->parpro.theta[j]);
        sint = sin(InputData[AI]->parpro.theta[j]);
        wexp = Complex(cost, sint);

        InputData[AI]->rays.wa[j] = InputData[AI]->rays.ra[j]*wexp;
        InputData[AI]->rays.wb[j] = InputData[AI]->rays.rb[j]*wexp;
        InputData[AI]->rays.wa[j1]= ( InputData[AI]->rays.ra1[j]+WI*(InputData[AI]->rays.ra[j]*InputData[AI]->aux.theta1[j]) )*wexp;
        InputData[AI]->rays.wb[j1]= ( InputData[AI]->rays.rb1[j]+WI*(InputData[AI]->rays.rb[j]*InputData[AI]->aux.theta1[j]) )*wexp;
    }

    // if it is a cathode lens (InputData[AI]->type.n_clens > 0), reset wb

    if ( InputData[AI]->type.n_clens )
    {
     wp1 = InputData[AI]->rays.wb[InputData[AI]->column.nj+1];
     nj2 = 2*InputData[AI]->column.nj;
     for (j = 1; j <= nj2; ++j)        InputData[AI]->rays.wb[j] -= wp1*InputData[AI]->rays.wa[j];
     for (j = 1; j <= InputData[AI]->column.nj; ++j)  InputData[AI]->rays.wbc[j] = conj(InputData[AI]->rays.wb[j]);
    }
    else
    {
     // if slope of wB != 0, reset wb

     if ( InputData[AI]->focus.slope_br != 0.0 || InputData[AI]->focus.slope_bc != 0.0)
     {
      // modify wb due to the change of the initial slope

      wp1 = Complex( InputData[AI]->focus.slope_br, InputData[AI]->focus.slope_bc) - InputData[AI]->rays.wb[InputData[AI]->column.nj+1];

      nj2 = 2*InputData[AI]->column.nj;
      for (j = 1; j <= nj2; ++j)
      InputData[AI]->rays.wb[j] = wp1*InputData[AI]->rays.wa[j] + InputData[AI]->rays.wb[j];

      for (j = 1; j <= InputData[AI]->column.nj; ++j)  InputData[AI]->rays.wbc[j] = conj(InputData[AI]->rays.wb[j]);
     }

     // if cathode B and cathode r are not zero (InputData[AI]->focus.bc and InputData[AI]->focus.rco != 0),
     // reset wb

     else if ( InputData[AI]->focus.bc != 0.0 && InputData[AI]->focus.rco != 0.0 )
     {
      wp1 = WI*0.5*AK*InputData[AI]->focus.bc*InputData[AI]->focus.rco*InputData[AI]->focus.rco/sqrt(InputData[AI]->lfield.va[1]);
      nj2 = 2*InputData[AI]->column.nj;
      for (j = 1; j <= nj2; ++j)        InputData[AI]->rays.wb[j] -= wp1*InputData[AI]->rays.wa[j];
      for (j = 1; j <= InputData[AI]->column.nj; ++j)  InputData[AI]->rays.wbc[j] = conj(InputData[AI]->rays.wb[j]);
     }
    }

    //  calculate wa(z), wa'(z) and wb(z) values at the image plane

    InputData[AI]->image.wai = InputData[AI]->rays.wa[  InputData[AI]->column.nj]
               +InputData[AI]->rays.wa[2*  InputData[AI]->column.nj]*(  InputData[AI]->focus.zia-InputData[AI]->zoi.zb);
    InputData[AI]->image.wa1i= InputData[AI]->rays.wa[2*  InputData[AI]->column.nj];
    InputData[AI]->image.wbi = InputData[AI]->rays.wb[  InputData[AI]->column.nj]
               +InputData[AI]->rays.wb[2*  InputData[AI]->column.nj]*(  InputData[AI]->focus.zia-InputData[AI]->zoi.zb);

}

//---------------------------------------------------------------------------
void Do_Autofocus_Cycles()
{
    int        i, focused = 0;
    int FS=0;
    String     message;
    OneDArray* data;

    InputData[AI]->ListBox1->Items->Add("Starting AutoFocus Scheme...");
    InputData[AI]->ListBox1->Items->Add("");
    InputData[AI]->ListBox1->Update();

    //  allocate memory for one dimension array holding focus element data

    data = new OneDArray [InputData[AI]->column.nlev+InputData[AI]->column.nleb+1];

    af.status = new int[51];
    for(i=0; i < 51; ++i) af.link[i] = new int[51];
    af.wg   = new double[InputData[AI]->focus.mcr+2];
    af.eps  = new double[InputData[AI]->focus.mcr+2];

    af.par  = new double[51];
    af.vpar = new double[51];
    af.ratio= new double[51];
    af.vname= new String[51];

    //  initialize focus weighting factors

    for(i=1; i <= InputData[AI]->focus.mcr+1; ++i)
    {
        af.wg[i] = 1.0;
        af.eps[i]= 1.e-9;
    }


    //  copy focusing variables into one dimensional array

    Copy_Focusing_Variables_Into_Temp_Data (data);

    Auto_Focus (data, &focused);

    if ( !focused )
    {
        InputData[AI]->FocusStatus = "";

        Plot_Field_and_Rays(InputData[AI]->Image2, "Paraxial Focusing Ray", 6, 1, FS);

        InputData[AI]->Panel2->Caption = "FOCUS_RAY";
        InputData[AI]->Panel2->Visible = true;
        
        message = ": Unable to achieve focus conditions specified by user.";
        message += " The initial lens potentials, excitations or number of";
        message += " computation intervals need to be changed";


/*
        int dot_pos = InputData[AI]->Caption.Pos('.');

        InputData[AI]->OutputLogName = InputData[AI]->Caption.Delete(dot_pos+1, 3) + "log";

        InputData[AI]->log_file = fopen(InputData[AI]->OutputLogName.c_str(), "w");

        Write_Out_Aber_Log_Data();

        fclose(InputData[AI]->log_file);

        if(InputData[AI]->log_file)
        {
                InputData[AI]->RichEdit2->Enabled = true;
                InputData[AI]->RichEdit2->Visible = true;
                InputData[AI]->RichEdit2->Lines->LoadFromFile(InputData[AI]->OutputLogName);

                InputData[AI]->Panel4->Caption = InputData[AI]->OutputLogName;
                InputData[AI]->Panel4->Visible = true;
        }
*/
        InputData[AI]->FocusStatus = "FAIL";

        InputData[AI]->ListBox1->Items->Add("Unable to achieve focus conditions specified by user");
        throw Exception(message);
    }

    InputData[AI]->FocusStatus = "OK";

    OpticsAber->UpTo3rdOrder->Enabled = true;

    Compute_Deflection_Rays ();

    Modify_Paraxial_Rays_for_Aperture_Case (InputData[AI]->rays.wb);
    Modify_Paraxial_Rays_for_Aperture_Case (InputData[AI]->rays.wm);
    Modify_Paraxial_Rays_for_Aperture_Case (InputData[AI]->rays.ws);
    Modify_Paraxial_Rays_for_Aperture_Case (InputData[AI]->rays.wt);

    Modify_Rb_Ray_for_Aperture_Case ();

    Compute_Deflection_Properties();

    if(InputData[AI]->focus.nap > 0)
    {
        Plot_Field_and_Rays(InputData[AI]->Image2, "Paraxial Focusing Ray", 6, 1, FS);

        InputData[AI]->Panel2->Caption = "FOCUS_RAY";
        InputData[AI]->Panel2->Visible = true;
    }

    delete[] data;
    delete[] af.status;
    for(i=0; i < 51; ++i) delete[] af.link[i];
    delete[] af.wg;
    delete[] af.par;
    delete[] af.vpar;
    delete[] af.ratio;
    delete[] af.vname;
}
//---------------------------------------------------------------------------
void Copy_Focusing_Variables_Into_Temp_Data (OneDArray data[])
{
    enum Elements {EL = 1, ML};
    enum Constraints {ZC = 1, SF, EX};

    int i, k, im;

    //  transfer data for electrostatic lenses

    for(i=1; i<= InputData[AI]->column.nlev; ++i)
    {
        data[i].ntype = EL;
        data[i].zc    =  InputData[AI]->elens[i].Get_zlv();
        data[i].sf    =  InputData[AI]->elens[i].Get_scalv();

        data[i].status[ZC] = 'F';
        data[i].status[SF] = 'F';

        data[i].status[EX] = 'F';

        for(k=1; k <=  InputData[AI]->elens[i].Get_nelec(); ++k)
            if( InputData[AI]->elens[i].Get_elvar(k) == 1) data[i].status[EX] = 'V';
    }

    //  transfer data for magnetic lenses

    for(i=InputData[AI]->column.nlev+1; i <= InputData[AI]->column.nlev+InputData[AI]->column.nleb; ++i)
    {
        im = i-InputData[AI]->column.nlev;

        data[i].ntype = ML;
        data[i].zc    =  InputData[AI]->mlens[im].Get_zlb();
        data[i].sf    =  InputData[AI]->mlens[im].Get_scalb();
        data[i].rs    =  InputData[AI]->mlens[im].Get_amlb();

        data[i].status[ZC] = 'F';
        data[i].status[SF] = 'F';

        data[i].status[EX] = 'F';

        if( InputData[AI]->mlens[im].Get_ntlb() > 0) data[i].status[EX] = 'V';
    }
}

//---------------------------------------------------------------------------
void Auto_Focus (OneDArray data[], int *pfocused)
{
    // set the master array for autofocus

    Set_Master_Array_For_Autofocus (data);

    // set the adjustable variable array for autofocus

    Set_Adjustable_Array_For_Autofocus ();

    //  start autofocus algorithm

    if(InputData[AI]->focus.mag == 0.0)
        Ray_Solution (InputData[AI]->focus.mcr, af.n_vpar, af.vpar, pfocused);
    else
        Ray_Solution (InputData[AI]->focus.mcr+1, af.n_vpar, af.vpar, pfocused);


    //  copy new electrode potentials computed by auto_focus
    //  into lens.epot_vele for display

    Reset_Electrode_Potentials ();
}
//---------------------------------------------------------------------------

//  function Set_Master_Array_For_Autofocus to write the focusing data
//  of electrostatic and magnetic lenses into a 1D master array

void Set_Master_Array_For_Autofocus (OneDArray data[])

{
    enum Elements { EL = 1, ML};
    enum Constraints { ZC = 1, SF, EX};
    int  i, j, k, nf;

    nf = InputData[AI]->column.nlev+InputData[AI]->column.nleb;

    //  initialize counter af.n_par = 0

    af.n_par = 0;

    //  put lenses data into af.par[]

    for(j=1; j <= nf; ++j)
    {
        i = data[j].ntype;

        af.par   [++af.n_par] =  data[j].zc;
        af.status[  af.n_par] = (data[j].status[ZC] == 'F') ? 0 : 1;
        af.par   [++af.n_par] =  data[j].sf;
        af.status[  af.n_par] = (data[j].status[SF] == 'F') ? 0 : 1;

        if(i != EL)
        {
            if(data[j].status[EX] == 'F')
            {
                af.par   [++af.n_par] = data[j].rs;
                af.status[  af.n_par] = 0;
            }
            else
            {
                af.par   [++af.n_par] = data[j].rs;
                af.status[  af.n_par] = 1;

                af.ratio[af.n_par] =  InputData[AI]->mlens[j-InputData[AI]->column.nlev].Get_mratio();
                af.vname[af.n_par] =  InputData[AI]->mlens[j-InputData[AI]->column.nlev].Get_mlink();
            }
        }
        else
            if(data[j].status[EX] == 'F')
                for(k=1; k <=  InputData[AI]->elens[j].Get_nelec(); ++k)
                {
                    af.par   [++af.n_par] =  InputData[AI]->elens[j].Get_vele(k);
                    af.status[  af.n_par] = 0;
                }
            else
                for(k=1; k <=  InputData[AI]->elens[j].Get_nelec(); ++k)
                {
                    af.par   [++af.n_par] =  InputData[AI]->elens[j].Get_vele(k);
                    af.status[  af.n_par] =  InputData[AI]->elens[j].Get_elvar(k);

                    af.ratio[af.n_par] =  InputData[AI]->elens[j].Get_vratio(k);
                    af.vname[af.n_par] =  InputData[AI]->elens[j].Get_vlink(k);
                }
    }

    //  set links between electrostatic lens potentials

    for(i=1; i <= af.n_par; ++i)
        for(j=1; j <= af.n_par; ++j) af.link[i][j] = 0;

    for(i=1; i <= af.n_par; ++i)
        for(j=1; j <= af.n_par; ++j)
        {
            if(i == j) continue;
            else if( af.vname[i] == af.vname[j]
                    && af.vname[i].Length() > 0 && i < j )
            af.link[i][j] = 1;
        }
}
//---------------------------------------------------------------------------
void Set_Adjustable_Array_For_Autofocus ()
{
    int j;

    //  initialize counter af.n_vpar = 0

    af.n_vpar = 0;

    //  put adjustable focusing variables into af.vpar[]

    for(j=1; j<= af.n_par; ++j)
        if( af.status[j] == 1 ) af.vpar[++af.n_vpar] = af.par[j];
        else continue;

    if(af.n_vpar == 0)
    {
        OpticsAber->Aber_FocusMessage = "No VARIABLE focusing parameter is specified";
        InputData[AI]->ListBox1->Items->Add("No VARIABLE focusing parameter is specified");
        throw Exception(": No VARIABLE focusing parameter is specified");
    }
}
//---------------------------------------------------------------------------
//
//       function Ray_Solution to set up the arrays and variables
//       required by function damped_least_squares () to minimise
//       the focusing errors for round and quadrupole lenses
//
//                     arrays & variables
//
//       nerr       is the number of focusing terms
//       nvar       is the number of values to be varied
//       err[]      is the array of weighted focusing errors
//
//       af.avar[]  is the array of values to be varied
//

void Ray_Solution (int nerr, int nvar, double avar[], int *pfocused)
{
    int    cycle, err_test, j, l, m, numd;
    int    nzi, flagr, cf;
    int    flag_adj, focused = 0;
    int    FS=0;

    double dr, damp, damp1, damp2, mf0, mf, mf1, mf2;
    double eps = 5.0e-10;
    double eps_mag = 1.0e-4;

    double *err, *ar0, *avar0, *ad0, *ar, *ad, *ra0_zcr, *ra_zcr, *ra_der;


    ad0    = new double [nvar+1];
    ad     = new double [nvar+1];
    ar0    = new double [nvar*(nvar+1)/2+1];
    ar     = new double [nvar*(nvar+1)/2+1];
    avar0  = new double [nvar+1];
    ra_zcr = new double [nerr+1];
    ra0_zcr= new double [nerr+1];
    ra_der = new double [nvar*(nvar+1)/2*nerr+1];
    err    = new double [nerr+1];

    Restore_Master_Array (avar);
    Restore_Focus_Variables_From_Master_Array ();
    Set_Mag_and_Elec_Lens_Fields ();
    Compute_Rays_Ra_and_Rb ();
    Set_Focus_Merit_Function (nerr, &mf0, ra0_zcr);

    //  store initial ra(z) and its 1st derivative

    for(j=1; j <= InputData[AI]->column.nj; ++j)
    {
        InputData[AI]->rays.ra_ini [j] = InputData[AI]->rays.ra [j];
        InputData[AI]->rays.ra1_ini[j] = InputData[AI]->rays.ra1[j];
    }

    for(m=1; m <= InputData[AI]->focus.mcr; ++m) InputData[AI]->rays.rai_ini[m] = InputData[AI]->rays.rai[m];


    //  plot initial lens rays wa(z) and wb(z)

    Compute_M_and_Theta ();
    Compute_Complex_Rays_Wa_and_Wb ();

    Plot_Field_and_Rays(InputData[AI]->Image2, "Paraxial Focusing Ray", 6, 1, FS);
    InputData[AI]->RichEdit1->Repaint();
    InputData[AI]->Image1->Repaint();

    InputData[AI]->Panel2->Caption = "FOCUS_RAY";
    InputData[AI]->Panel2->Visible = true;


    //  do up to 100 focus cycles

    for (cycle=1; cycle<=50; ++cycle)
    {
        flag_adj = 0;

        for (l = 1; l <= nvar; ++l) avar0[l] = avar[l];

        // initialise some variables

        damp1 = 0.02;
        numd  = 0;
        flagr = 0;

        // calculate first derivatives of

        Calculate_Ra_Derivatives_To_Variable
        (nerr, nvar, avar0, ra0_zcr, ra_der);

        // calculate refine matrix ar

        for (l = 1; l <= nvar; ++l)             ad0[l] = 0.0;
        for (l = 1; l <= nvar*(nvar+1)/2; ++l)  ar0[l] = 0.0;

        Calculate_Focus_Matrix (nerr, nvar, ra0_zcr, ar0, ad0, ra_der);

        // set damping factor damp

        start1:
        ++numd;
        Set_Damping_Factor (&damp, damp1, &damp2, numd);

        // reset refine matrix with damping factor

        start2:
        for (l = 1; l <= nvar*(nvar+1)/2; ++l)  ar[l] = ar0[l];
        Set_Focus_Matrix (nvar, ar, ad, ad0, damp);

        // solve refine matrix equation

        Solve_Refine_Matrix_Equation (ar, ad, nvar);

        // set new parameters and check if they satisfy constraints

        for (l = 1; l <= nvar; ++l)
        {
//            if( fabs(ad[l]) >= fabs(avar0[l]) ) ad[l] *= 0.02;
            if( fabs(ad[l]) >= fabs(avar0[l]) ) ad[l] *= 0.5;

            avar[l] = avar0[l] + ad[l];

            if(avar0[l] * avar[l] < 0.0) avar[l] *= -1.0;
        }

        Restore_Master_Array (avar);
        Restore_Focus_Variables_From_Master_Array ();
        Set_Mag_and_Elec_Lens_Fields ();
        Compute_Rays_Ra_and_Rb ();
        Set_Focus_Merit_Function (nerr, &mf, ra_zcr);

        // search for the optimum damping factor

        if (numd <  0) goto end2;
        if (numd == 0) goto end1;
        if (numd == 1)
        {
            mf1 = mf;
            goto start1;
        }

        if (numd == 2)
        {
            if (mf1 >= mf)  mf2 = mf;
            else
            {
                mf2   = mf1;
                mf1   = mf;
                damp2 = damp1;
                damp1 = damp;
            }
            goto start1;
        }

        if (mf >= mf2)
        {
            damp = damp2;
            numd = 0;
            goto start2;
        }
        else if (damp < 1.e-4 || damp > 1.e3) goto end2;
        else
        {
            mf1 = mf2;
            mf2 = mf;
            damp1 = damp2;
            damp2 = damp;
            goto start1;
        }

        end1:
        if (mf > mf2)
        {
            damp = damp2;
            numd = -1;
            goto start2;
        }

        end2:
        if (mf > mf0)
        {
            if (flagr == 0 && damp <= 20.0)
            {
                flagr = 1;
                damp1 = 20.0;
                numd  = 0;
                goto start1;
            }
            else  for (l = 1; l <= nvar; ++l)  avar[l] = avar0[l];
        }

        Restore_Master_Array (avar);
        Restore_Focus_Variables_From_Master_Array ();
        Set_Mag_and_Elec_Lens_Fields ();
        Compute_Rays_Ra_and_Rb ();
        Set_Focus_Merit_Function (nerr, &mf0, ra0_zcr);


        if (InputData[AI]->focus.df > 0.0) Adjust_Integration_Intervals(&flag_adj);

        if(flag_adj) continue;

        InputData[AI]->ListBox1->Items->Strings[InputData[AI]->ListBox1->Items->Count-1]
        = "Autofocusing:  Cycle "+ IntToStr(cycle)
        + "     Focus Error (mm) = " + String(mf*1.0e3);
        InputData[AI]->ListBox1->Update();

        Compute_M_and_Theta ();

        Compute_Complex_Rays_Wa_and_Wb ();

        Plot_Field_and_Rays(InputData[AI]->Image2, "Paraxial Focusing Ray", 6, 1, FS);
        InputData[AI]->RichEdit1->Repaint();
        InputData[AI]->Image1->Repaint();

        InputData[AI]->Panel2->Caption = "FOCUS_RAY";
        InputData[AI]->Panel2->Visible = true;

        // calculate weighted errors

        for(nzi=1; nzi <= nerr; ++nzi)
            if(nzi <= InputData[AI]->focus.mcr)
            {
                dr = InputData[AI]->rays.rai[nzi];
                err[nzi] = fabs( dr * af.wg[nzi] );
            }
            else
            {
                dr = InputData[AI]->rays.rbi[InputData[AI]->focus.mcr]-InputData[AI]->focus.mag;
                err[nzi] = fabs( dr * af.wg[nzi] );
            }


        // test for convergence

        err_test = 0;

        if(nerr == InputData[AI]->focus.mcr)
        {
            for(nzi=1; nzi <= nerr; ++nzi)
                if ( err[nzi] > eps ) err_test = 1;
        }
        else
        {
            for(nzi=1; nzi <= InputData[AI]->focus.mcr; ++nzi)
                if ( err[nzi] > eps ) err_test = 1;

            if ( err[nerr] > eps_mag ) err_test = 1;
        }

        if(err_test == 0)
        {
//            cf = Check_If_Specified_Focus();
            if(InputData[AI]->focus.mcr_arb == 0)
                cf = Check_If_Specified_Focus();
            else
                cf = 1;

            if(cf == 0)
            {
                if(InputData[AI]->focus.mcr_req == 0)
                        Reset_Variable_Focusing_Parameters(avar);
                else
                {
                        focused = 0;
                        break;
                }
            }
            else
            {
                focused = 1;
                break;
            }
        }
    }

    if( !focused )
    {
        Write_Out_Non_Focus_Message
        (1, 0, InputData[AI]->rays.ra_ini, InputData[AI]->rays.ra1_ini, InputData[AI]->rays.rai_ini);

        Write_Out_Non_Focus_Message
        (2, 0, InputData[AI]->rays.ra, InputData[AI]->rays.ra1, InputData[AI]->rays.rai);
    }

    // return focus status flag through a pointer

    *pfocused = focused;

    delete[] ad0;
    delete[] ad;
    delete[] ar0;
    delete[] ar;
    delete[] avar0;
    delete[] ra_zcr;
    delete[] ra0_zcr;
    delete[] ra_der;
    delete[] err;
}
//---------------------------------------------------------------------------
void Set_Focus_Merit_Function(int nerr, double *mf, double ra_zcr[])
{
    int k;
    double aw, s2 = 0.0;

    for(k=1; k <= nerr; ++k)
        if(k <= InputData[AI]->focus.mcr) ra_zcr[k] = InputData[AI]->rays.rai[k];
        else               ra_zcr[k] = InputData[AI]->rays.rbi[InputData[AI]->focus.mcr]-InputData[AI]->focus.mag;

    for (k = 1; k <= nerr; ++k)
    {
        aw  = ra_zcr[k]*af.wg[k];
        s2 += aw*aw;
    }

    *mf = sqrt(s2);
}
//---------------------------------------------------------------------------
void Calculate_Ra_Derivatives_To_Variable
    (int nerr, int nvar, double avar[], double ra0_zcr[], double ra_der[])
{
    double  am = 0.0, mf, delta;
    double *ami, *ra_zcr;
    int     i, k, l;

    delta = 0.002;

    ami     = new double [nvar+1];
    ra_zcr  = new double [nerr+1];

    for (l = 1; l <= nvar; ++l)
    {
        ami[l] = 0.0;

        avar[l] += delta;

        Restore_Master_Array (avar);
        Restore_Focus_Variables_From_Master_Array ();
        Set_Mag_and_Elec_Lens_Fields ();
        Compute_Rays_Ra_and_Rb ();
        Set_Focus_Merit_Function (nerr, &mf, ra_zcr);

        avar[l] -= delta;

        for (k = 1; k <= nerr; ++k)
        {
            i         = (l-1)*nerr + k;
            ra_der[i] = (ra_zcr[k]-ra0_zcr[k])/delta;

            if (ami[l] < fabs(ra_der[i]))  ami[l] = fabs(ra_der[i]);
        }
        if (am < ami[l])  am = ami[l];
    }

    for (l = 1; l <= nvar; ++l)
        if (ami[l] > 0.0 && ami[l] < 1.e-5*am)
            for (k = 1; k <= nerr; ++k)
                ra_der[(l-1)*nerr+k] = 0.0;

    delete[] ami;
    delete[] ra_zcr;
}
//---------------------------------------------------------------------------
void Set_Damping_Factor
    (double *damp, double damp1, double *damp2, int numd)
{
    if (numd == 1)  *damp = damp1;
    else  if (numd == 2)
    {
        *damp2 = damp1 + damp1;
        *damp  = *damp2;
    }
    else  *damp = (damp1 > *damp2) ? 0.5 * *damp2 : *damp + *damp;
}
//---------------------------------------------------------------------------
void Calculate_Focus_Matrix
 (int nerr, int nvar, double ra0_zcr[], double ar[], double ad[], double ra_der[])
{
    int k, l, m, n = 0;

    for (l = 1; l <= nvar; ++l)
    for (m = l; m <= nvar; ++m)
    {
        ++n;
        for (k = 1; k <= nerr; ++k)
            ar[n] += ra_der[(l-1)*nerr+k] * ra_der[(m-1)*nerr+k];
    }

    for (l = 1; l <= nvar; ++l)
    for (k = 1; k <= nerr; ++k)
        ad[l] -= ra_der[(l-1)*nerr+k]*ra0_zcr[k];
}
//---------------------------------------------------------------------------
void Set_Focus_Matrix
 (int nvar, double ar[], double ad[], double ad0[], double damp)
{
    int l, n, k;

    n = 1;
    k = nvar;

    for (l = 1; l <= nvar; ++l)
    {
        ar[n] *= 1.0 + damp;
        ad[l] = ad0[l];
        n += k;
        --k;
    }
}
//---------------------------------------------------------------------------
void Solve_Refine_Matrix_Equation (double p[], double q[], int l1)
{
    int   l2, l0, l11, ia, l, la, lb, i, i0, i1, i2, k, m ,ma, n;
    double pd, pm, qx;

    l2 = l1*(l1+1)/2;
    l0 = l1 - 1;

    // gaussian elimination

    ia  = 0;
    l11 = l1;
    for (l = 1; l <= l0; ++l)
    {
        i1 = ia + 1;
        i2 = ia + l11;
        pd = (p[i1] == 0.0) ? 1.0 : p[i1];
        for (i = i1; i <= i2; ++i)  p[i] /= pd;
        q[l] /= pd;
        la = l + 1;
        lb = l11;
        ma = ia;
        i0 = i1;
        for ( k = la; k <= l1; ++k)
        {
            ma += lb;
            ++i0;
            pm = p[i0]*pd;
            m = ma;
            for (n = i0; n <= i2; ++n)
            {
                ++m;
                p[m] -= pm*p[n];
            }
            q[k] -= pm*q[l];
            --lb;
        }
        ia += l11;
        --l11;
    }

    pd = (p[l2] == 0.0) ? 1.0 :  p[l2];
    q[l1] /= pd;

    //  backward substitution

    la = l1;
    for (l = 1; l <= l0; ++l)
    {
        --la;
        i0 = ia - l + 1;
        qx = q[la];
        i  = la;
        for (k = i0; k <= ia; ++k)
        {
            ++i;
            qx -= p[k]*q[i];
        }
        q[la] = qx;
        ++l11;
        ia -= l11;
    }
}
//---------------------------------------------------------------------------
int Check_If_Specified_Focus()
{
    int j, mcr, n;
    int over_focused;
    double zb, rb_zo;


    mcr = ( InputData[AI]->type.nasymp_ob == 0) ? 0 : -1;


    if(fabs(InputData[AI]->rays.ra[InputData[AI]->column.nj]) <= af.eps[InputData[AI]->focus.mcr]) ++mcr;


    for(j=2; j < InputData[AI]->column.nj-1; ++j)
    {
        if( InputData[AI]->rays.ra[j]*InputData[AI]->rays.ra[j+1] > 0.0 ) continue;
        if( InputData[AI]->rays.ra[j]*InputData[AI]->rays.ra[j+1] < 0.0 ) ++mcr;
    }


    zb = InputData[AI]->rays.z[InputData[AI]->column.nj];
    if(zb < InputData[AI]->focus.zia) ++mcr;


    if(InputData[AI]->focus.mcr_req == 0)
    {
        if(mcr == InputData[AI]->focus.mcr) return (1);
        else if(mcr > InputData[AI]->focus.mcr)
        {
                for(n=1; n <= InputData[AI]->focus.mcr; ++n)
                {
                        over_focused = Find_If_This_Section_Is_Over_Focused(n);

                        if(over_focused) Reset_Strengths_Of_Lenses(n, 0.25);
                }

                return (0);
        }
        else
                return (0);
    }
    else
    {
        Find_Z_Positions_Of_Ray_Ra_Crossing_Axis ();

        if(InputData[AI]->focus.zcr[InputData[AI]->focus.mcr] < InputData[AI]->focus.zia)
        {
                ++InputData[AI]->focus.mcr;
                InputData[AI]->focus.zcr[InputData[AI]->focus.mcr] = InputData[AI]->focus.zia;
        }

        if(   InputData[AI]->focus.mcr_max == 0 && InputData[AI]->focus.mcr == InputData[AI]->focus.mcr_req
           || InputData[AI]->focus.mcr_max == 1 && InputData[AI]->focus.mcr <= InputData[AI]->focus.mcr_req )
        {
                for(j=1; j <= InputData[AI]->focus.mcr; ++j) InputData[AI]->aux.j_zc[j] = 0;

                Compute_Rai_Ra1i_and_Rbi ();

                rb_zo = 1.0;
                for(j=1; j <= InputData[AI]->focus.mcr; ++j)
                {
                        InputData[AI]->parpro.mag_section[j] = InputData[AI]->rays.rbi[j]/rb_zo;
                        rb_zo = InputData[AI]->rays.rbi[j];

                }

                return (1);
        }
        else
        {
                if(InputData[AI]->focus.mcr < InputData[AI]->focus.mcr_req)
                        IntImageForm = new TNewImageForm(Application, 2);

                if(InputData[AI]->focus.mcr > InputData[AI]->focus.mcr_req)
                        IntImageForm = new TNewImageForm(Application, 3);

                IntImageForm->ShowModal();
                return (0);
        }
    }
}
//---------------------------------------------------------------------------
int Find_If_This_Section_Is_Over_Focused(int n)
{
  int j, mcr = 0;
  double zo_n, zi_n;

  zo_n = (n == 1) ? InputData[AI]->focus.zoa : InputData[AI]->focus.zcr[n-1];
  zi_n = InputData[AI]->focus.zcr[n];

  for(j=1; j <= InputData[AI]->column.nj-2; ++j)
  {
    if(fabs(InputData[AI]->rays.z[j]-zo_n) > 1.e-4*InputData[AI]->rays.h_min && InputData[AI]->rays.z[j]-zo_n < 0.) continue;
    if(fabs(InputData[AI]->rays.z[j]-zi_n) > 1.e-4*InputData[AI]->rays.h_min && InputData[AI]->rays.z[j]-zi_n > 0.) continue;
    
    if(InputData[AI]->rays.ra[j]*InputData[AI]->rays.ra[j+1] < 0.0) ++mcr;
  }

  return mcr;
}
//---------------------------------------------------------------------------
void Reset_Strengths_Of_Lenses(int n, double afactor)
{
    int nl, nele, num_ele;
    double zo_n, zi_n, za, zb, new_amlb, dv_left, dv_right, dv_max, new_vele;

    zo_n = (n == 1) ? InputData[AI]->focus.zoa : InputData[AI]->focus.zcr[n-1];
    zi_n = InputData[AI]->focus.zcr[n];

    for(nl=1; nl <= InputData[AI]->column.nleb; ++nl)
    {
        if( InputData[AI]->mlens[nl].Get_ntlb())
        {
             InputData[AI]->mlens[nl].Set_Field_Range_Of_Mag_Lens(&za, &zb);

            if(zb < zo_n || za > zi_n) continue;

            new_amlb = afactor* InputData[AI]->mlens[nl].Get_amlb();

             InputData[AI]->mlens[nl].Set_amlb(new_amlb);
        }
    }

    for(nl=1; nl <= InputData[AI]->column.nlev; ++nl)
    {
        num_ele =  InputData[AI]->elens[nl].Get_nelec();

        for(nele=1; nele <= num_ele; ++nele)
            if( InputData[AI]->elens[nl].Get_elvar(nele))
            {
                 InputData[AI]->elens[nl].Set_Field_Range_Of_Ele_Lens(&za, &zb);

                if(zb < zo_n || za > zi_n) continue;

                dv_left = dv_right = 0.0;
                if(nele > 1)
                    dv_left  =  InputData[AI]->elens[nl].Get_vele(nele)- InputData[AI]->elens[nl].Get_vele(nele-1);
                if(nele < num_ele)
                    dv_right =  InputData[AI]->elens[nl].Get_vele(nele)- InputData[AI]->elens[nl].Get_vele(nele+1);

                dv_max = (fabs(dv_left) > fabs(dv_right)) ? fabs(dv_left) : fabs(dv_right);

                if(dv_left > 0.0 && dv_right > 0.0)
                    new_vele =  InputData[AI]->elens[nl].Get_vele(nele) - afactor*dv_max;
                else if(dv_left < 0.0 && dv_right < 0.0)
                    new_vele =  InputData[AI]->elens[nl].Get_vele(nele) + afactor*dv_max;
                else if(dv_left * dv_right < 0.0)
                    new_vele = 0.5*( InputData[AI]->elens[nl].Get_vele(nele-1)+ InputData[AI]->elens[nl].Get_vele(nele+1));

                 InputData[AI]->elens[nl].Set_vele(nele, new_vele);
            }
    }
}
//---------------------------------------------------------------------------
void Reset_Variable_Focusing_Parameters(double avar[])
{
    int j, n;
    OneDArray* data;

    //  allocate memory for one dimension array holding focus element data

    data = new OneDArray [InputData[AI]->column.nlev+InputData[AI]->column.nleb+1];

    Copy_Focusing_Variables_Into_Temp_Data (data);

    Set_Master_Array_For_Autofocus (data);

    //  put lenses adjustable data into avar[]

    n = 0;
    for(j=1; j <= af.n_par; ++j)
        if( af.status[j] == 1 ) avar[++n] = af.par[j];
    else continue;

    delete[] data;
}
//---------------------------------------------------------------------------
void Restore_Master_Array (double avar[])
{
    int i, j, k = 0;

    //  write avar back into par

    for(i=1; i <= af.n_par; ++i)
    {
        if(af.status[i] == 1) af.par[i] = avar[++k];

        //  set up array of ratios

        for(j=1; j <= af.n_par; ++j)
        if(af.link[j][i] == 1)
        {
            af.par[i] = af.ratio[i] * af.par[j];
            break;
        }
    }
}
//---------------------------------------------------------------------------
//
//  function Restore_Focus_Variables_From_Master_Array to write the new 1d
//  master array back into the original multi-part arrays in the form to be
//  used by functions for computing focusung rays
//
//
void Restore_Focus_Variables_From_Master_Array ()
{
    int i, j, k = 0;

    //  put electrostatic lenses data back into the lens arrays

    if(InputData[AI]->column.nlev > 0)
        for(i=1; i <= InputData[AI]->column.nlev; ++i)
        {
             InputData[AI]->elens[i].Set_zlv  (af.par[++k]);
             InputData[AI]->elens[i].Set_scalv(af.par[++k]);
            for(j=1; j <=  InputData[AI]->elens[i].Get_nelec(); ++j)
                 InputData[AI]->elens[i].Set_vele(j, af.par[++k]);
        }

    //  put magnetic lenses data back into the lens arrays

    if(InputData[AI]->column.nleb > 0)
        for(i=1; i <= InputData[AI]->column.nleb; ++i)
        {
             InputData[AI]->mlens[i].Set_zlb  (af.par[++k]);
             InputData[AI]->mlens[i].Set_scalb(af.par[++k]);
             InputData[AI]->mlens[i].Set_amlb (af.par[++k]);
        }
}
//---------------------------------------------------------------------------
void Reset_Electrode_Potentials ()
{
    int i, j, n;

    if(InputData[AI]->column.nlev == 0) return;

    for(n=1; n <= InputData[AI]->epot.num; ++n)
        for(i=1; i <= InputData[AI]->column.nlev; ++i)
            for(j=1; j <=  InputData[AI]->elens[i].Get_nelec(); ++j)
                if( InputData[AI]->epot.name[n] ==  InputData[AI]->elens[i].Get_vname(j) )
                    InputData[AI]->epot.vele[n] =  InputData[AI]->elens[i].Get_vele(j);
}
//---------------------------------------------------------------------------
void Write_Out_Non_Focus_Message
 (int kf, int k_log, double ra[], double ra1[], double rai[])
{
    double dr, zcr_ini[51];
    int    j, k, n, mcr, over_focused, nzi;
    char   c_dr[15];

    //  check if the column is over-focused or out-focused with the initial
    //  lens potentials and excitation settinds
    //  if over-focused, find initial image position

    mcr = 0;
    for(j=1; j <= InputData[AI]->column.nj-1; ++j)
        if(ra[j]*ra[j+1] < 0.0)
            zcr_ini[++mcr] = Set_Z_Where_Ra_Equal_To_Zero(j, ra);

    if( InputData[AI]->rays.z[InputData[AI]->column.nj] < InputData[AI]->focus.zia )
    {
        if(   ra[InputData[AI]->column.nj] > 0.0 && ra1[InputData[AI]->column.nj] < 0.0
           || ra[InputData[AI]->column.nj] < 0.0 && ra1[InputData[AI]->column.nj] > 0.0 )

        if(fabs(ra1[InputData[AI]->column.nj]) > 1.0e-4*InputData[AI]->rays.h_min)
            zcr_ini[++mcr] = InputData[AI]->rays.z[InputData[AI]->column.nj] - ra[InputData[AI]->column.nj]/ra1[InputData[AI]->column.nj];
    }
    else
    {
        if(fabs(ra[InputData[AI]->column.nj]) <= 1.0e-4*InputData[AI]->rays.h_min)
            zcr_ini[++mcr] = InputData[AI]->focus.zia;
    }

    if(mcr == 0)
        over_focused = 0;
    else
        over_focused = 1;

    //  output initial values of focusing parameters and resulting
    //  initial image position zcr_ini or focus error rai_ini

    if(k_log == 0)
    {
      InputData[AI]->ListBox1->Items->Add("");
      if(kf == 1)
        InputData[AI]->ListBox1->Items->Add
        ("INITIAL FOCUSING PARAMETERS AND RESULTS");
      else
        InputData[AI]->ListBox1->Items->Add
        ("FINAL FOCUSING PARAMETERS AND RESULTS");
      InputData[AI]->ListBox1->Update();

      for(n=1; n <= InputData[AI]->column.nlev; ++n)
      {
        String ele_err = " ELE. LENS " + IntToStr(n) + " Potentials (Volts):   ";

        for(k=1; k <=  InputData[AI]->elens[n].Get_nelec(); ++k)
            if(kf == 1) ele_err += String( InputData[AI]->elens[n].Get_vele_ini(k)) + "  ";
            else        ele_err += String( InputData[AI]->elens[n].Get_vele(k)) + "  ";

        InputData[AI]->ListBox1->Items->Add(ele_err);
        InputData[AI]->ListBox1->Update();
      }

      InputData[AI]->ListBox1->Items->Add("");
      for(n=1; n <= InputData[AI]->column.nleb; ++n)
      {
        String mag_err = " Mag. LENS " + IntToStr(n) + " Excitations (AmpTurns):   ";

        if(kf == 1)
            mag_err += String( InputData[AI]->mlens[n].Get_amlb_ini()* InputData[AI]->mlens[n].Get_ex());
        else
            mag_err += String( InputData[AI]->mlens[n].Get_amlb()* InputData[AI]->mlens[n].Get_ex());

        InputData[AI]->ListBox1->Items->Add(mag_err);
        InputData[AI]->ListBox1->Update();
      }


      InputData[AI]->ListBox1->Items->Add("");
      InputData[AI]->ListBox1->Items->Add("The Focus Error at Each Specified Image Plane:");
      InputData[AI]->ListBox1->Update();

      for(nzi=1; nzi <= InputData[AI]->focus.mcr; ++nzi)
      {
            dr = rai[nzi];
            sprintf(c_dr, "%12.6lf", dr*1.e3);

            String s_dr = c_dr;

            if(nzi < InputData[AI]->focus.mcr)
            {
                if(nzi == 1) InputData[AI]->ListBox1->Items->Add
                            ("Focus error dr (mm) at the 1st intermediate image plane = "
                            + s_dr);
                else if(nzi == 2) InputData[AI]->ListBox1->Items->Add
                            ("Focus error dr (mm) at the 2nd intermediate image plane = "
                            + s_dr);
                else if(nzi == 3) InputData[AI]->ListBox1->Items->Add
                            ("Focus error dr (mm) at the 3rd intermediate image plane = "
                            + s_dr);
                else InputData[AI]->ListBox1->Items->Add
                            ("Focus error dr (mm) at the " +IntToStr(nzi)+"th intermediate image plane"
                            + s_dr);
            }
            else InputData[AI]->ListBox1->Items->Add
                            ("Focus error dr (mm) at the final image plane            = "
                            + s_dr);

            InputData[AI]->ListBox1->Update();
      }

      InputData[AI]->ListBox1->Items->Add("");
      if(over_focused == 0)
      {
        InputData[AI]->ListBox1->Items->Add("No Image Found Between the Object and Final Image Planes");
        InputData[AI]->ListBox1->Update();
      }
      else
      {
        InputData[AI]->ListBox1->Items->Add("The Found Image Positions:");
        InputData[AI]->ListBox1->Update();

        for(nzi=1; nzi <= mcr; ++nzi)
        {
            if(nzi == 1)
                InputData[AI]->ListBox1->Items->Add
                ("Image position(s) zi (mm) = " + String(zcr_ini[1]*1.0e3));
            else
                InputData[AI]->ListBox1->Items->Add
                ("                  zi (mm) = " + String(zcr_ini[nzi]*1.0e3));

            InputData[AI]->ListBox1->Update();
        }
      }
    }
    else
    {
      fprintf(InputData[AI]->log_file, "\n");
      fprintf(InputData[AI]->log_file, "The Focus Error at Each Specified Image Plane:\n\n");

      for(nzi=1; nzi <= InputData[AI]->focus.mcr; ++nzi)
      {
            dr = rai[nzi];

            if(nzi < InputData[AI]->focus.mcr)
            {
                if(nzi == 1)
                  fprintf(InputData[AI]->log_file, "Focus error dr (mm) at the 1st intermediate image plane = %12.6f\n", dr);
                else if(nzi == 2)
                  fprintf(InputData[AI]->log_file, "Focus error dr (mm) at the 2nd intermediate image plane = %12.6f\n", dr);
                else if(nzi == 3)
                  fprintf(InputData[AI]->log_file, "Focus error dr (mm) at the 3rd intermediate image plane = %12.6f\n", dr);
                else
                  fprintf(InputData[AI]->log_file, "Focus error dr (mm) at the %1dth intermediate image plane = %12.6f\n", dr);
            }
            else
                  fprintf(InputData[AI]->log_file, "Focus error dr (mm) at the final image plane            = %12.6f\n", dr);
      }

      fprintf(InputData[AI]->log_file, "\n");
      if(over_focused == 0)
        fprintf(InputData[AI]->log_file, "No Image Found Between the Object and Final Image Planes\n");
      else
      {
        fprintf(InputData[AI]->log_file, "The Found Image Positions:\n\n");

        for(nzi=1; nzi <= mcr; ++nzi)
        {
            if(nzi == 1)
                fprintf(InputData[AI]->log_file, "Image position(s) zi (mm) = %12.6f\n", zcr_ini[1]*1.0e3);
            else
                fprintf(InputData[AI]->log_file, "                  zi (mm) = %12.6f\n", zcr_ini[nzi]*1.0e3);
        }
      }
    }
}
//---------------------------------------------------------------------------
void Compute_Deflection_Rays ()
{
    int j;

    //  initialize complex deflection field arrays

    for(j=1; j <= InputData[AI]->column.nj; ++j)
    {
        InputData[AI]->dfield.wd1[j] = InputData[AI]->dfield.wd3[j] = W0;
        InputData[AI]->dfield.wf1[j] = InputData[AI]->dfield.wf3[j] = W0;
        InputData[AI]->dfield.wh1[j] = InputData[AI]->dfield.wh3[j] = W0;
    }

    //  initialize 3rd order harmonics flag InputData[AI]->dfield.id3 to 0

    InputData[AI]->dfield.id3 = 0;

//    if(InputData[AI]->focus.n5th == 1)
//        for(j=1; j <= InputData[AI]->column.nj; ++j)
//        {
//            InputData[AI]->dfield.wd5 [j] = W0;
//            InputData[AI]->dfield.wf5 [j] = W0;
//            InputData[AI]->dfield.wh5 [j] = W0;
//            InputData[AI]->dfield.wd11[j] = InputData[AI]->dfield.wd12[j] = W0;
//            InputData[AI]->dfield.wf11[j] = InputData[AI]->dfield.wf12[j] = W0;
//            InputData[AI]->dfield.wh11[j] = InputData[AI]->dfield.wh12[j] = W0;
//        }

    //  set main deflection functions wd1(z) and wd3(z)

    Set_Deflection_Fields("main", InputData[AI]->type.nmain, InputData[AI]->column.ndem, InputData[AI]->maindef);

    //  set  sub deflection functions wf1(z) and wf3(z)

    Set_Deflection_Fields("sub", InputData[AI]->type.nsub, InputData[AI]->column.ndes, InputData[AI]->subdef);

    //  set tertiary deflection functions wh1(z) and wh3(z)

    Set_Deflection_Fields("tert", InputData[AI]->type.ntert, InputData[AI]->column.ndet, InputData[AI]->tertdef);

    //  calculate complex trajectories wm(z), ws(z) and wt(z)

    Compute_Rays_wm_ws_and_wt(InputData[AI]->rays.wm, InputData[AI]->dfield.wd1, InputData[AI]->type.nmain);
    Compute_Rays_wm_ws_and_wt(InputData[AI]->rays.ws, InputData[AI]->dfield.wf1, InputData[AI]->type.nsub);
    Compute_Rays_wm_ws_and_wt(InputData[AI]->rays.wt, InputData[AI]->dfield.wh1, InputData[AI]->type.ntert);

    //  calculate wm(z), ws(z) and wt(z) values at the image plane

    InputData[AI]->image.wmi = InputData[AI]->rays.wm[InputData[AI]->column.nj] + InputData[AI]->rays.wm[2*InputData[AI]->column.nj]*(InputData[AI]->focus.zia-InputData[AI]->zoi.zb);
    InputData[AI]->image.wsi = InputData[AI]->rays.ws[InputData[AI]->column.nj] + InputData[AI]->rays.ws[2*InputData[AI]->column.nj]*(InputData[AI]->focus.zia-InputData[AI]->zoi.zb);
    InputData[AI]->image.wti = InputData[AI]->rays.wt[InputData[AI]->column.nj] + InputData[AI]->rays.wt[2*InputData[AI]->column.nj]*(InputData[AI]->focus.zia-InputData[AI]->zoi.zb);
}
//---------------------------------------------------------------------------
void Set_Deflection_Fields
    (String ID, String def_type, int ndef, Deflector mstdef[])
{
    int     j, m, mh, n, nd;
    double  ra,vs;
    double  *z0, *dh;
    Complex wexp;
    Complex *w1a, *w1a1, *w1a2, *w3a, *w5a;

    if(ndef == 0) return;

    //  allocate memory for w1a[], w1a1[], w1a2[], w3a[] and w5a[]

    w1a  = new Complex[InputData[AI]->column.nj+1];
    w1a1 = new Complex[InputData[AI]->column.nj+1];
    w1a2 = new Complex[InputData[AI]->column.nj+1];
    w3a  = new Complex[InputData[AI]->column.nj+1];
    w5a  = new Complex[InputData[AI]->column.nj+1];

    //  do loop for each deflector

    for(n=1; n <= ndef; ++n)
    {
        nd = mstdef[n].Get_nd();

        //  allocate memory for z0[], d1[] and d3[]

        z0 = new double[nd+1];
        dh = new double[nd+1];

        //  do loop for each deflection harmonics

        for(m=1; m <= 2; ++m)
        {
            mh = 2*m-1;

            mstdef[n].Set_Deflection_Functions_To_Position(m, z0, dh);

            //  check if there is any 3rd and 5th order deflection
            //  harmonics, and if so, reset flags InputData[AI]->dfield.id3 and InputData[AI]->dfield.id5

            if(mh == 3)
                for(j=1; j <= nd; ++j) if(dh[j] != 0.0) InputData[AI]->dfield.id3 = 1;
            if(mh == 5)
                for(j=1; j <= nd; ++j) if(dh[j] != 0.0) InputData[AI]->dfield.id5 = 1;

            //  set rotation angle ra (in radians)

            ra = mstdef[n].Get_radef()*atan(1.0)/45.0;

            //  set values of wexp  = cos(mh*ra)   + i * sin(mh*ra)

            wexp  = Complex( cos((double)mh*ra), sin((double)mh*ra));

            //  interpolate field distribution and its derivative
            //  at the specified values of z

            Quintic_Interpolate(z0, dh, nd, InputData[AI]->rays.z, InputData[AI]->aux.bb,
            InputData[AI]->aux.bb1, InputData[AI]->aux.bb2, InputData[AI]->aux.bb3, InputData[AI]->aux.bb4, 1, InputData[AI]->column.nj, 0);

            if(mh == 1)
            {
                for(j=1; j <= InputData[AI]->column.nj; ++j) w1a[j] = wexp*InputData[AI]->aux.bb[j];

//                if(InputData[AI]->focus.n5th == 1)
//                    for(j=1; j <= InputData[AI]->column.nj; ++j)
//                    {
//                        w1a1[j] = wexp*InputData[AI]->aux.bb1[j];
//                        w1a2[j] = wexp*InputData[AI]->aux.bb2[j];
//                    }
            }

            if(mh == 3)
                for(j=1; j <= InputData[AI]->column.nj; ++j) w3a[j] = wexp*InputData[AI]->aux.bb[j];

            if(mh == 5)
                for(j=1; j <= InputData[AI]->column.nj; ++j) w5a[j] = wexp*InputData[AI]->aux.bb[j];
        }

        if(ID == "main")
            for(j=1; j <= InputData[AI]->column.nj; ++j)
            {
                InputData[AI]->dfield.wd1[j] += w1a[j];
                InputData[AI]->dfield.wd3[j] += w3a[j];

//                if(InputData[AI]->focus.n5th == 1)
//                {
//                    InputData[AI]->dfield.wd11[j] += w1a1[j];
//                    InputData[AI]->dfield.wd12[j] += w1a2[j];
//                    InputData[AI]->dfield.wd5[j]  += w5a[j];
//                }
            }
        else if(ID == "sub")
            for(j=1; j <= InputData[AI]->column.nj; ++j)
            {
                InputData[AI]->dfield.wf1[j] += w1a[j];
                InputData[AI]->dfield.wf3[j] += w3a[j];

//                if(InputData[AI]->focus.n5th == 1)
//                {
//                    InputData[AI]->dfield.wf11[j] += w1a1[j];
//                    InputData[AI]->dfield.wf12[j] += w1a2[j];
//                    InputData[AI]->dfield.wf5[j]  += w5a[j];
//                }
            }
        else if(ID == "tert")
            for(j=1; j <= InputData[AI]->column.nj; ++j)
            {
                InputData[AI]->dfield.wh1[j] += w1a[j];
                InputData[AI]->dfield.wh3[j] += w3a[j];

//                if(InputData[AI]->focus.n5th == 1)
//                {
//                    InputData[AI]->dfield.wh11[j] += w1a1[j];
//                    InputData[AI]->dfield.wh12[j] += w1a2[j];
//                    InputData[AI]->dfield.wh5[j]  += w5a[j];
//                }
            }

        delete[] z0;
        delete[] dh;
    }


    //  recalculate w1(z), w3(z) and w5(z), which are devided by sqrt(va(z))
    //  for magnetic deflector and devided by va(z) for electrostatic deflector

    if(ID == "main")
        for(j=1; j <= InputData[AI]->column.nj; ++j)
        {
            vs = 1.0/InputData[AI]->lfield.va[j];
            if(def_type == "magdef") vs = sqrt(vs);

            InputData[AI]->dfield.wd1[j] *= vs;
            InputData[AI]->dfield.wd3[j] *= vs;

//            if(InputData[AI]->focus.n5th == 1)
//            {
//                InputData[AI]->dfield.wd11[j] *= vs;
//                InputData[AI]->dfield.wd12[j] *= vs;
//                InputData[AI]->dfield.wd5[j]  *= vs;
//            }
        }
    else if(ID == "sub")
        for(j=1; j <= InputData[AI]->column.nj; ++j)
        {
            vs = 1.0/InputData[AI]->lfield.va[j];
            if(def_type == "magdef") vs = sqrt(vs);

            InputData[AI]->dfield.wf1[j] *= vs;
            InputData[AI]->dfield.wf3[j] *= vs;

//            if(InputData[AI]->focus.n5th == 1)
//            {
//                InputData[AI]->dfield.wf11[j] *= vs;
//                InputData[AI]->dfield.wf12[j] *= vs;
//                InputData[AI]->dfield.wf5[j]  *= vs;
//            }
        }
    else if(ID == "tert")
        for(j=1; j <= InputData[AI]->column.nj; ++j)
        {
            vs = 1.0/InputData[AI]->lfield.va[j];
            if(def_type == "magdef") vs = sqrt(vs);

            InputData[AI]->dfield.wh1[j] *= vs;
            InputData[AI]->dfield.wh3[j] *= vs;

//            if(InputData[AI]->focus.n5th == 1)
//            {
//                InputData[AI]->dfield.wh11[j] *= vs;
//                InputData[AI]->dfield.wh12[j] *= vs;
//                InputData[AI]->dfield.wh5[j]  *= vs;
//            }
        }


    delete[] w1a;
    delete[] w1a1;
    delete[] w1a2;
    delete[] w3a;
    delete[] w5a;
}
//---------------------------------------------------------------------------
void Compute_Rays_wm_ws_and_wt
 (Complex wd[], Complex wd1[], String def_type)
{
    int    j, j1;
    double a1, vs;

    for(j=1; j <= InputData[AI]->column.nj; ++j)
    {
        j1 = InputData[AI]->column.nj+j;
        wd[j] = W0;
        wd[j1]= W0;
    }

    if(def_type == "") return;

    //  set various constants

    a1=0.5/sqrt( InputData[AI]->lfield.va[1] );
    if(def_type == "magdef") a1 *= -sqrt(2.0*ETA);

    //  calculate complex deflection ray and its first derivative

    for(j=1; j <= InputData[AI]->column.nj; ++j)
    {
        vs = sqrt( InputData[AI]->lfield.va[j] );
        InputData[AI]->aux.wspar1[j] = wd1[j]*conj(InputData[AI]->rays.wb[j])*vs;
        InputData[AI]->aux.wspar2[j] = wd1[j]*conj(InputData[AI]->rays.wa[j])*vs;
    }

    Integrate_a_Complex_Function (InputData[AI]->rays.z, InputData[AI]->aux.wspar1, InputData[AI]->column.nj, InputData[AI]->aux.wint1);
    Integrate_a_Complex_Function (InputData[AI]->rays.z, InputData[AI]->aux.wspar2, InputData[AI]->column.nj, InputData[AI]->aux.wint2);

    for(j=1; j <= InputData[AI]->column.nj; ++j)
    {
        j1 = InputData[AI]->column.nj+j;
        wd[j] = a1*( -InputData[AI]->rays.wa[j] *InputData[AI]->aux.wint1[j]+ InputData[AI]->rays.wb[j] *InputData[AI]->aux.wint2[j] );
        wd[j1]= a1*( -InputData[AI]->rays.wa[j1]*InputData[AI]->aux.wint1[j]+ InputData[AI]->rays.wb[j1]*InputData[AI]->aux.wint2[j] );
    }
}
//---------------------------------------------------------------------------
void Integrate_a_Complex_Function
    (double x[], Complex w[], int n, Complex wi[])
{
    int    i;
    double h;

    //  set initial value of integral

    wi[1] = 0.0;

    //  calculate integral

    for (i = 1; i < n; i+=2)
    {
        h = x[i+1] - x[i];
        wi[i+1] = wi[i] + (5.*w[i] + 8.*w[i+1] - w[i+2])*h/12.0;
        wi[i+2] = wi[i] + (   w[i] + 4.*w[i+1] + w[i+2])*h/3.0;
    }

}
//---------------------------------------------------------------------------

//  modify the initial slopes of complex ray wr(z) to force it cross the axis
//  at the real aperture plane zap

void Modify_Paraxial_Rays_for_Aperture_Case(Complex wr[])
{
    int     j, j1;
    Complex wr_slope, wa_zap, wr_zap;

    if(InputData[AI]->focus.nap == 0) return;
    else if(InputData[AI]->focus.nap == 2)

    //  if there is a virtual aperture plane (before or after the object
    //  plane of column), the initial slope of ray wr(z) is calculated
    //  by assuming there is no e. or m. field between zap and zo

    wr_slope = abs(wr[1])/(InputData[AI]->focus.zoa-InputData[AI]->focus.zap);

    else if(InputData[AI]->focus.nap == 1)
    {
        //  if there is a real aperture plane (between object and image
        //  planes), the initial slope of ray wr(z) is computed to
        //  satisfy: wr_new(zap) = 0

        if(InputData[AI]->focus.zap <= InputData[AI]->zoi.za)
        {
            wa_zap   = InputData[AI]->focus.zap-InputData[AI]->focus.zoa;
            wr_zap   = wr[1];
        }
        else if(InputData[AI]->focus.zap >= InputData[AI]->zoi.zb)
        {
            wa_zap = InputData[AI]->rays.wa[InputData[AI]->column.nj] + InputData[AI]->rays.wa[2*InputData[AI]->column.nj]*(InputData[AI]->focus.zap-InputData[AI]->zoi.zb);
            wr_zap = wr[InputData[AI]->column.nj] + wr[2*InputData[AI]->column.nj]*(InputData[AI]->focus.zap-InputData[AI]->zoi.zb);
        }
        else
        {
            if(InputData[AI]->aux.j_ap > 0)
            {
                wa_zap = InputData[AI]->rays.wa[InputData[AI]->aux.j_ap];
                wr_zap = wr[InputData[AI]->aux.j_ap];
            }
            else
            {
                wa_zap = Set_Ray_Values_at_a_Given_Plane(InputData[AI]->focus.zap, InputData[AI]->rays.wa);
                wr_zap = Set_Ray_Values_at_a_Given_Plane(InputData[AI]->focus.zap, wr);
            }
        }

        if(InputData[AI]->focus.ap_dia > 0.)
            InputData[AI]->focus.alpha_o  = atan(0.5*InputData[AI]->focus.ap_dia/abs(wa_zap));

        //  compute new slopes of rays wb(z), wm(z), ws(z) and wt(z)

        wr_slope = -wr_zap/wa_zap;
    }

    //  reconstruct the new rays wb(z), wm(z), ws(z) and wt(z)

    for(j=1; j <= InputData[AI]->column.nj; ++j)
    {
        j1 = j+InputData[AI]->column.nj;

        wr[j]  = wr_slope*InputData[AI]->rays.wa[j]  + wr[j];
        wr[j1] = wr_slope*InputData[AI]->rays.wa[j1] + wr[j1];
    }
}
//---------------------------------------------------------------------------
Complex Set_Ray_Values_at_a_Given_Plane(double zp, Complex wr[])

{
  int    j, j1, j2, j3, j4, lens_field_free;
  double  x, h_21, h_32, h_43;
  Complex wr0, wr1, wr2, wr3, wr4, wr_zp;

  for(j=2; j <= InputData[AI]->column.nj; ++j)
  {
   if(InputData[AI]->rays.z[j] < zp) continue;

   j1 = j-2;
   j2 = j-1;
   j3 = j;
   j4 = j+1;
   break;
  }

  h_21 = fabs(InputData[AI]->rays.z[j2]-InputData[AI]->rays.z[j1]);
  h_32 = fabs(InputData[AI]->rays.z[j3]-InputData[AI]->rays.z[j2]);
  h_43 = fabs(InputData[AI]->rays.z[j4]-InputData[AI]->rays.z[j3]);

  lens_field_free =   InputData[AI]->lfield.va[j2] == InputData[AI]->lfield.va[j3]
                   && (   fabs(h_32-h_21) > InputData[AI]->rays.h_min*1.0e-3
                       || fabs(h_32-h_43) > InputData[AI]->rays.h_min*1.0e-3 );


  if(lens_field_free)
   wr_zp = wr[j2] + (wr[j3]-wr[j2])/(InputData[AI]->rays.z[j3]-InputData[AI]->rays.z[j2])*(zp-InputData[AI]->rays.z[j2]);
  else
  {
   x    = 2.*(zp-InputData[AI]->rays.z[j3]+0.5*InputData[AI]->rays.h[j3])/InputData[AI]->rays.h[j3];

   wr0 = (-wr[j1] + 9.*( wr[j2] + wr[j3]) - wr[j4])/16.;
   wr1 = ( wr[j1] - 27.*(wr[j2] - wr[j3]) - wr[j4])/48.;
   wr2 = ( wr[j1] -      wr[j2] - wr[j3]  + wr[j4])/16.;
   wr3 = (-wr[j1] + 3.*( wr[j2] - wr[j3]) + wr[j4])/48.;

   wr_zp   = (wr0+(wr1+(wr2+wr3*x)*x)*x);
  }

  return wr_zp;
}
//---------------------------------------------------------------------------

//  modify the initial slopes of real ray rb(z) to force it cross the axis
//  at the real aperture plane zap

void Modify_Rb_Ray_for_Aperture_Case()
{
    int    j;
    double rb_slope, ra_zap, rb_zap;

    if(InputData[AI]->focus.nap == 0) return;
    else if(InputData[AI]->focus.nap == 2)

    //  if there is a virtual aperture plane (before or after the object
    //  plane of column), the initial slope of ray wr(z) is calculated
    //  by assuming there is no e. or m. field between zap and zo

    rb_slope = InputData[AI]->rays.rb[1]/(InputData[AI]->focus.zoa-InputData[AI]->focus.zap);

    else if(InputData[AI]->focus.nap == 1)
    {
        //  if there is a real aperture plane (between object and image
        //  planes), the initial slope of ray wr(z) is computed to
        //  satisfy: wr_new(zap) = 0

        if(InputData[AI]->focus.zap <= InputData[AI]->zoi.za)
        {
            ra_zap   = InputData[AI]->focus.zap-InputData[AI]->focus.zoa;
            rb_zap   = InputData[AI]->rays.rb[1];
        }
        else if(InputData[AI]->focus.zap >= InputData[AI]->zoi.zb)
        {
            ra_zap = InputData[AI]->rays.ra[InputData[AI]->column.nj] + InputData[AI]->rays.ra1[InputData[AI]->column.nj]*(InputData[AI]->focus.zap-InputData[AI]->zoi.zb);
            rb_zap = InputData[AI]->rays.rb[InputData[AI]->column.nj] + InputData[AI]->rays.ra1[InputData[AI]->column.nj]*(InputData[AI]->focus.zap-InputData[AI]->zoi.zb);
        }
        else
        {
            if(InputData[AI]->aux.j_ap > 0)
            {
                ra_zap = InputData[AI]->rays.ra[InputData[AI]->aux.j_ap];
                rb_zap = InputData[AI]->rays.rb[InputData[AI]->aux.j_ap];
            }
            else
            {
                ra_zap = Set_Ra_Rb_Values_at_a_Given_Plane(InputData[AI]->focus.zap, InputData[AI]->rays.ra);
                rb_zap = Set_Ra_Rb_Values_at_a_Given_Plane(InputData[AI]->focus.zap, InputData[AI]->rays.rb);
            }
        }

        //  compute new slopes of rays wb(z), wm(z), ws(z) and wt(z)

        rb_slope = -rb_zap/ra_zap;
    }

    //  reconstruct the new rb ray rb_display(z)

    for(j=1; j <= InputData[AI]->column.nj; ++j)
    {
        InputData[AI]->rays.rb_display[j ] = rb_slope*InputData[AI]->rays.ra [j] + InputData[AI]->rays.rb [j];
        InputData[AI]->rays.rb1_display[j] = rb_slope*InputData[AI]->rays.ra1[j] + InputData[AI]->rays.rb1[j];
    }
}
//---------------------------------------------------------------------------
double Set_Ra_Rb_Values_at_a_Given_Plane(double zp, double wr[])

{
  int    j, j1, j2, j3, j4, lens_field_free;
  double x, h_21, h_32, h_43;
  double wr0, wr1, wr2, wr3, wr4, wr_zp;

  for(j=2; j <= InputData[AI]->column.nj; ++j)
  {
   if(InputData[AI]->rays.z[j] < zp) continue;

   j1 = j-2;
   j2 = j-1;
   j3 = j;
   j4 = j+1;
   break;
  }

  h_21 = fabs(InputData[AI]->rays.z[j2]-InputData[AI]->rays.z[j1]);
  h_32 = fabs(InputData[AI]->rays.z[j3]-InputData[AI]->rays.z[j2]);
  h_43 = fabs(InputData[AI]->rays.z[j4]-InputData[AI]->rays.z[j3]);

  lens_field_free =   InputData[AI]->lfield.va[j2] == InputData[AI]->lfield.va[j3]
                   && (   fabs(h_32-h_21) > InputData[AI]->rays.h_min*1.0e-3
                       || fabs(h_32-h_43) > InputData[AI]->rays.h_min*1.0e-3 );


  if(lens_field_free)
   wr_zp = wr[j2] + (wr[j3]-wr[j2])/(InputData[AI]->rays.z[j3]-InputData[AI]->rays.z[j2])*(zp-InputData[AI]->rays.z[j2]);
  else
  {
   x    = 2.*(zp-InputData[AI]->rays.z[j3]+0.5*InputData[AI]->rays.h[j3])/InputData[AI]->rays.h[j3];

   wr0 = (-wr[j1] + 9.*( wr[j2] + wr[j3]) - wr[j4])/16.;
   wr1 = ( wr[j1] - 27.*(wr[j2] - wr[j3]) - wr[j4])/48.;
   wr2 = ( wr[j1] -      wr[j2] - wr[j3]  + wr[j4])/16.;
   wr3 = (-wr[j1] + 3.*( wr[j2] - wr[j3]) + wr[j4])/48.;

   wr_zp   = (wr0+(wr1+(wr2+wr3*x)*x)*x);
  }

  return wr_zp;
}
//---------------------------------------------------------------------------
void Compute_Deflection_Properties()
{
    int     nj1, nj2;
    Complex vb, vm, vs, vt;

    // compute deflection sensitivities (dsm, dss and dst)
    // and direction (psim, psis and psit)

    InputData[AI]->parpro.dsm = abs(InputData[AI]->image.wmi);
    InputData[AI]->parpro.psim= (InputData[AI]->parpro.dsm != 0.0) ? arg(InputData[AI]->image.wmi) : 0.0;
    InputData[AI]->parpro.dss = abs(InputData[AI]->image.wsi);
    InputData[AI]->parpro.psis= (InputData[AI]->parpro.dss != 0.0) ? arg(InputData[AI]->image.wsi) : 0.0;
    InputData[AI]->parpro.dst = abs(InputData[AI]->image.wti);
    InputData[AI]->parpro.psit= (InputData[AI]->parpro.dst != 0.0) ? arg(InputData[AI]->image.wti) : 0.0;

    //  compute normalized ray slopes at object and image planes

    nj1 = InputData[AI]->column.nj+1;
    nj2 = 2*InputData[AI]->column.nj;

    InputData[AI]->parpro.wb_slo = (InputData[AI]->image.wbi != W0) ? InputData[AI]->rays.wb[nj1]/InputData[AI]->image.wbi : W0;
    InputData[AI]->parpro.wm_slo = (InputData[AI]->image.wmi != W0) ? InputData[AI]->rays.wm[nj1]/InputData[AI]->image.wmi : W0;
    InputData[AI]->parpro.ws_slo = (InputData[AI]->image.wsi != W0) ? InputData[AI]->rays.ws[nj1]/InputData[AI]->image.wsi : W0;
    InputData[AI]->parpro.wt_slo = (InputData[AI]->image.wti != W0) ? InputData[AI]->rays.wt[nj1]/InputData[AI]->image.wti : W0;

    InputData[AI]->parpro.wb_sli = (InputData[AI]->image.wbi != W0) ? InputData[AI]->rays.wb[nj2]/InputData[AI]->image.wbi : W0;
    InputData[AI]->parpro.wm_sli = (InputData[AI]->image.wmi != W0) ? InputData[AI]->rays.wm[nj2]/InputData[AI]->image.wmi : W0;
    InputData[AI]->parpro.ws_sli = (InputData[AI]->image.wsi != W0) ? InputData[AI]->rays.ws[nj2]/InputData[AI]->image.wsi : W0;
    InputData[AI]->parpro.wt_sli = (InputData[AI]->image.wti != W0) ? InputData[AI]->rays.wt[nj2]/InputData[AI]->image.wti : W0;

    //  set vectors of shaped beam and main, sub and tertiary deflection
    //  fields at the up-right corner of image plane

    if(InputData[AI]->focus.fb == 0.0) InputData[AI]->focus.fb  = InputData[AI]->focus.fb_o *fabs(InputData[AI]->parpro.mag);

    vb = Complex(0.5*InputData[AI]->focus.fb, 0.5*InputData[AI]->focus.fb);
    vm = Complex(0.5*InputData[AI]->focus.fm, 0.5*InputData[AI]->focus.fm);
    vs = Complex(0.5*InputData[AI]->focus.fs, 0.5*InputData[AI]->focus.fs);
    vt = Complex(0.5*InputData[AI]->focus.ft, 0.5*InputData[AI]->focus.ft);

    //  compute ray landing angles at the up-right corner of image plane

    InputData[AI]->parpro.xb_landi = atan( real(InputData[AI]->parpro.wb_sli) * abs(vb) );
    InputData[AI]->parpro.yb_landi = atan( imag(InputData[AI]->parpro.wb_sli) * abs(vb) );
    InputData[AI]->parpro.xm_landi = atan( real(InputData[AI]->parpro.wm_sli) * abs(vm) );
    InputData[AI]->parpro.ym_landi = atan( imag(InputData[AI]->parpro.wm_sli) * abs(vm) );
    InputData[AI]->parpro.xs_landi = atan( real(InputData[AI]->parpro.ws_sli) * abs(vs) );
    InputData[AI]->parpro.ys_landi = atan( imag(InputData[AI]->parpro.ws_sli) * abs(vs) );
    InputData[AI]->parpro.xt_landi = atan( real(InputData[AI]->parpro.wt_sli) * abs(vt) );
    InputData[AI]->parpro.yt_landi = atan( imag(InputData[AI]->parpro.wt_sli) * abs(vt) );
}
//---------------------------------------------------------------------------
void Compute_2nd_Derivatives_of_Rays()
{
    double xm, xs, xt;
    int    j, j1, j2;
    Complex wv, wvb, wvb1;

    //  set constants xm, xs and xt

    xm = (InputData[AI]->type.nmain == "eledef") ? 0.5 : -AK;
    xs = (InputData[AI]->type.nsub  == "eledef") ? 0.5 : -AK;
    xt = (InputData[AI]->type.ntert == "eledef") ? 0.5 : -AK;

    //  calculate second derivatives of rays:
    //  wa(z), wb(z), wm(z), ws(z) and wt(z)

    for(j=1; j <= InputData[AI]->column.nj; ++j)
    {
        j1  = InputData[AI]->column.nj+j;
        j2  = InputData[AI]->column.nj+j1;
        wv  = WI*AK/sqrt( InputData[AI]->lfield.va[j] );
        wvb = -0.5*InputData[AI]->lfield.va1[j] + wv*InputData[AI]->lfield.b[j];
        wvb1= -0.25*InputData[AI]->lfield.va2[j]+ 0.5*WI*AK*InputData[AI]->lfield.b1[j];

        InputData[AI]->rays.wa[j2] = wvb*InputData[AI]->rays.wa[j1]+wvb1*InputData[AI]->rays.wa[j];
        InputData[AI]->rays.wb[j2] = wvb*InputData[AI]->rays.wb[j1]+wvb1*InputData[AI]->rays.wb[j];
        InputData[AI]->rays.wm[j2] = wvb*InputData[AI]->rays.wm[j1]+wvb1*InputData[AI]->rays.wm[j]-xm*InputData[AI]->dfield.wd1[j];
        InputData[AI]->rays.ws[j2] = wvb*InputData[AI]->rays.ws[j1]+wvb1*InputData[AI]->rays.ws[j]-xs*InputData[AI]->dfield.wf1[j];
        InputData[AI]->rays.wt[j2] = wvb*InputData[AI]->rays.wt[j1]+wvb1*InputData[AI]->rays.wt[j]-xt*InputData[AI]->dfield.wh1[j];
    }
}
//---------------------------------------------------------------------------
void Reset_Deflection_Functions()
{
    int j;

    //  reset the deflection functions wd1, wd3, wd1c, wf1, wf3, wf3c
    //  wh1, wh3 and wh1c

    for(j=1; j <= InputData[AI]->column.nj; ++j)
    {
        if(InputData[AI]->image.wmi != W0)
        {
            InputData[AI]->dfield.wd1 [j] /= InputData[AI]->image.wmi;
            InputData[AI]->dfield.wd3 [j] /= conj(InputData[AI]->image.wmi);
            InputData[AI]->dfield.wd1c[j] = conj( InputData[AI]->dfield.wd1[j] );
            InputData[AI]->dfield.wd3c[j] = conj( InputData[AI]->dfield.wd3[j] );

//            if(InputData[AI]->focus.n5th == 1)
//            {
//                InputData[AI]->dfield.wd11[j] /= InputData[AI]->image.wmi;
//                InputData[AI]->dfield.wd12[j] /= InputData[AI]->image.wmi;
//                InputData[AI]->dfield.wd5 [j] /= InputData[AI]->image.wmi;
//            }
        }

        if(InputData[AI]->image.wsi != W0)
        {
            InputData[AI]->dfield.wf1[j]  /= InputData[AI]->image.wsi;
            InputData[AI]->dfield.wf3[j]  /= conj(InputData[AI]->image.wsi);
            InputData[AI]->dfield.wf1c[j]= conj( InputData[AI]->dfield.wf1[j] );
            InputData[AI]->dfield.wf3c[j]= conj( InputData[AI]->dfield.wf3[j] );

//            if(InputData[AI]->focus.n5th == 1)
//            {
//                InputData[AI]->dfield.wf11[j] /= InputData[AI]->image.wsi;
//                InputData[AI]->dfield.wf12[j] /= InputData[AI]->image.wsi;
//                InputData[AI]->dfield.wf5 [j] /= InputData[AI]->image.wsi;
//            }
        }

        if(InputData[AI]->image.wti != W0)
        {
            InputData[AI]->dfield.wh1[j]  /= InputData[AI]->image.wti;
            InputData[AI]->dfield.wh3[j]  /= conj(InputData[AI]->image.wti);
            InputData[AI]->dfield.wh1c[j]= conj( InputData[AI]->dfield.wh1[j] );
            InputData[AI]->dfield.wh3c[j]= conj( InputData[AI]->dfield.wh3[j] );

//            if(InputData[AI]->focus.n5th == 1)
//            {
//                InputData[AI]->dfield.wh11[j] /= InputData[AI]->image.wti;
//                InputData[AI]->dfield.wh12[j] /= InputData[AI]->image.wti;
//                InputData[AI]->dfield.wh5 [j] /= InputData[AI]->image.wti;
//            }
        }
    }
}
//---------------------------------------------------------------------------
void Normalize_Paraxial_Rays()
{
    int j;

    //  reset all the principal rays to obtain the unit values
    //  at the image plane

    for(j=1; j <= InputData[AI]->column.nj3; ++j)
    {
        if(InputData[AI]->image.wa1i != W0) InputData[AI]->rays.wa[j] /= InputData[AI]->image.wa1i;
        if(InputData[AI]->image.wbi  != W0) InputData[AI]->rays.wb[j] /= InputData[AI]->image.wbi;
        if(InputData[AI]->image.wmi  != W0) InputData[AI]->rays.wm[j] /= InputData[AI]->image.wmi;
        if(InputData[AI]->image.wsi  != W0) InputData[AI]->rays.ws[j] /= InputData[AI]->image.wsi;
        if(InputData[AI]->image.wti  != W0) InputData[AI]->rays.wt[j] /= InputData[AI]->image.wti;

        //  compute complex conjugates of rays:
        //  wa(z), wb(z), wm(z), ws(z) and wt(z)

        InputData[AI]->rays.wac[j] =conj( InputData[AI]->rays.wa[j] );
        InputData[AI]->rays.wbc[j] =conj( InputData[AI]->rays.wb[j] );
        InputData[AI]->rays.wmc[j] =conj( InputData[AI]->rays.wm[j] );
        InputData[AI]->rays.wsc[j] =conj( InputData[AI]->rays.ws[j] );
        InputData[AI]->rays.wtc[j] =conj( InputData[AI]->rays.wt[j] );
    }
}
//---------------------------------------------------------------------------
void Compute_3rd_Order_Geo_AB_Coefs()
{
    //  set ray present status

    Set_Ray_Present(0);

    //  set flag arrays in and i4

    Set_Flags_in_and_i4(flag.in, 1, 0);
    Set_Flags_in_and_i4(flag.i4, 2, 0);

    //  store all paraxial rays in array wray[5][InputData[AI]->column.nj3]

    Store_Paraxial_Rays(0);

    //  initialize aberration coefficients

    Initialize_AB_Coeffs();

    //  compute the aberration coefficients

    Compute_Normal_3rd_Order_Geo_AB_Coefs();

    if(InputData[AI]->dfield.id3 != 0) Compute_Fourfold_3rd_Order_Geo_AB_Coefs();
}
//---------------------------------------------------------------------------

//  InputData[AI]->rays.present[1] = 1: ray wa(z) is to be used for computing ab. coefs.
//  InputData[AI]->rays.present[2] = 1: ray wb(z) is to be used for computing ab. coefs.
//  InputData[AI]->rays.present[3] = 1: ray wm(z) is to be used for computing ab. coefs.
//  InputData[AI]->rays.present[4] = 1: ray ws(z) is to be used for computing ab. coefs.
//  InputData[AI]->rays.present[5] = 1: ray wt(z) is to be used for computing ab. coefs.

void Set_Ray_Present (int asy)
{
    InputData[AI]->rays.present[1] = InputData[AI]->focus.alpha + InputData[AI]->focus.alpha_o + InputData[AI]->focus.ap_dia > 0.;
    InputData[AI]->rays.present[2] = InputData[AI]->focus.fb + InputData[AI]->focus.fb_o != 0.;
    InputData[AI]->rays.present[3] = InputData[AI]->column.ndem != 0 ;
    InputData[AI]->rays.present[4] = InputData[AI]->column.ndes != 0 ;
    InputData[AI]->rays.present[5] = InputData[AI]->column.ndet != 0 ;

//    if(asy == 1) InputData[AI]->rays.present[5] = InputData[AI]->focus.pasy > 0;
}
//---------------------------------------------------------------------------
void Set_Flags_in_and_i4 (int flg[][6][6], int n, int asy)
{
    int i, j, k, index[6];

    //  initialize flg[6][6][6] to 0

    for(i=1; i <= 5; ++i)
        for(j=1; j <= 5; ++j)
            for(k=1; k <= 5; ++k) flg[i][j][k] = 0;

    //  set 1 to the appropriate elements of array flg[][][]

    for(i=1; i <= 5; ++i)   if(InputData[AI]->rays.present[i])
        for(j=1; j <= 5; ++j)  if(InputData[AI]->rays.present[j])
            for(k=1; k <= 5; ++k) if(InputData[AI]->rays.present[k])
            {
                if(n == 1)      Sort_Dummy_Arguments(i, j, k, 0, 0, index, 1, 2);
                else if(n == 2) Sort_Dummy_Arguments(i, j, k, 0, 0, index, 1, 3);
                else if(n == 3) Sort_Dummy_Arguments(i, j, k, 0, 0, index, 2, 3);

                if(asy == 1 && (i < 5 && j < 5 && k < 5)) continue;

                flg[index[1]][index[2]][index[3]] = 1;
            }
}
//---------------------------------------------------------------------------

//  sorting dummy arguments i, j, k, l, m in the order: 1, 3, 4, 5, 2, and 
//  assigning the sorted arguments in a new array index[]

//  istart = the starting position for sorting
//  isend  = the ending   position for sorting

void Sort_Dummy_Arguments
 (int i, int j, int k, int l, int m, int index[], int istart, int iend)
{
    int pos, ii, ip, a[6];

    //  assign i, j, k, l, m into an array a[1], a[2], a[3], a[4], a[5]

    a[1]=i; a[2]=j; a[3]=k; a[4]=l; a[5]=m;

    //  do loop ii from No. istart to No. iend to find the element
    //  a[ii] = 2, and assign this element into a new array index[] with
    //  the subscript: iend, iend-1, iend-2, ..., then reset the element
    //  a[ii] = 0. pos is the subscript of array index[], which the next
    //  argument goes for

    pos = iend;
    for(ii=istart; ii <= iend; ++ii)
        if(a[ii] == 2)
        {
            index[pos--] = a[ii];
            a[ii] = 0;
        }

    //  assign the Max. element of array a[] into array index[]
    //  with the subscript: pos, pos-1, ..., istart, and reset
    //  this Max. element of a[] to 0.

    for(ip=pos; ip >= istart; --ip)
        index[ip] = Max_Dummy(a, istart, iend);

    if(istart == 2) index[1] = i;
    if(iend   == 2) index[3] = k;

    if(iend == 3 && l != 0)
    {
        istart = 4;
        iend = 5;

        Sort_Dummy_Arguments(i, j, k, l, m, index, istart, iend);
    }
}
//---------------------------------------------------------------------------
int Max_Dummy(int a[], int istart, int iend)
{
    int i, max, mi;

    mi = 0;
    max = 1;
    for(i=istart; i <= iend; ++i)
        if(a[i] > max)
        {
            max = a[i];
            mi = i;
        }

        a[mi] = 0;

  return max;
}
//---------------------------------------------------------------------------
void Store_Paraxial_Rays(int asy)
{
    int j;

    for(j=1; j <= InputData[AI]->column.nj3; ++j)
    {
        InputData[AI]->rays.wray[0][j] = W0;
        InputData[AI]->rays.wray[1][j] = InputData[AI]->rays.wa[j];
        InputData[AI]->rays.wray[2][j] = InputData[AI]->rays.wb[j];
        InputData[AI]->rays.wray[3][j] = InputData[AI]->rays.wm[j];
        InputData[AI]->rays.wray[4][j] = InputData[AI]->rays.ws[j];

        if(asy == 0)      InputData[AI]->rays.wray[5][j] = InputData[AI]->rays.wt[j];
        else if(asy >= 3) InputData[AI]->rays.wray[5][j] = W0;
//        else
//        {
//            if(lens.mlasy + lens.elasy > 0)
//            {
//                if(asy == 1) InputData[AI]->rays.wray[5][j] = InputData[AI]->rays.wmr[j];
//                if(asy == 2) InputData[AI]->rays.wray[5][j] = InputData[AI]->rays.wtr[j];
//            }
//            else InputData[AI]->rays.wray[5][j] = W0;
//        }
    }
}
//---------------------------------------------------------------------------
void Initialize_AB_Coeffs()
{
    int i, j, k;

    for(i=1; i <= 5; ++i)
    {
        InputData[AI]->abers.wabc[i] = W0;
        for(j=1; j <= 5; ++j)
            for(k=1; k <= 5; ++k)
            {
                InputData[AI]->abers.wabn[i][j][k] = W0;
                InputData[AI]->abers.wab4[i][j][k] = W0;
            }
    }
}
//---------------------------------------------------------------------------
void Compute_Normal_3rd_Order_Geo_AB_Coefs()
{
    int i, j, k, index[6];

    InputData[AI]->ListBox1->Items->Add
     ("Computing ordinary aberration coefficients");
    InputData[AI]->ListBox1->Update();

    //  do loop for all the combination of the normal aberration coefficients

    for(i=1; i <= 5; ++i)   if(InputData[AI]->rays.present[i])
        for(j=1; j <= 5; ++j)  if(InputData[AI]->rays.present[j])
            for(k=1; k <= 5; ++k) if(InputData[AI]->rays.present[k])
            {
                Sort_Dummy_Arguments (i, j, k, 0, 0, index, 1, 2);

                if(flag.in[index[1]][index[2]][index[3]] == 0) continue;

                InputData[AI]->abers.wabn[index[1]][index[2]][index[3]] +=
                    Normal_3rd_Order_Geo_AB_Coefs(i, j, k);
            }


    //  set the imaginary parts of some special aberrations to zero

    InputData[AI]->abers.wabn[1][1][1] = Complex(real(InputData[AI]->abers.wabn[1][1][1]), 0.);
    InputData[AI]->abers.wabn[1][2][2] = Complex(real(InputData[AI]->abers.wabn[1][2][2]), 0.);
    InputData[AI]->abers.wabn[1][3][3] = Complex(real(InputData[AI]->abers.wabn[1][3][3]), 0.);
    InputData[AI]->abers.wabn[1][4][4] = Complex(real(InputData[AI]->abers.wabn[1][4][4]), 0.);
    InputData[AI]->abers.wabn[1][5][5] = Complex(real(InputData[AI]->abers.wabn[1][5][5]), 0.);
}
//---------------------------------------------------------------------------
Complex Normal_3rd_Order_Geo_AB_Coefs(int k1, int k2, int k3)
{
    int     j,  j1,   j2, nj1,  nj2;
    double  vx1, vx2, bx1, dza, dzb;
    Complex wc, w1nj, w2nj, w3cnj, w1n1, w2n1, w3cn1,
            w10, w11, w12, w20, w21, w22, w3c0, w3c1, w3c2,
            wac0, wac1, wac2, wd, wdc, wf, wfc, wh, whc;
    Complex wc1,  wc2,  wc3,  wc4, wc5,  wc6,  wc7,  wc8, wint, wgabn;

    nj1 = InputData[AI]->column.nj+1;
    nj2 = 2*InputData[AI]->column.nj;
    dza = InputData[AI]->zoi.za-InputData[AI]->focus.zoa;
    dzb = InputData[AI]->focus.zia-InputData[AI]->zoi.zb;

    Set_Deflection_Flags(k1, k2, k3, 0, 0);

    wc = W0;
    if(k1 > 1 && k2 > 1 && k3 > 1)
    {
        w1nj =      InputData[AI]->rays.wray[k1][InputData[AI]->column.nj]  +      InputData[AI]->rays.wray[k1][nj2] *dzb;
        w2nj =      InputData[AI]->rays.wray[k2][InputData[AI]->column.nj]  +      InputData[AI]->rays.wray[k2][nj2] *dzb;
        w3cnj= conj(InputData[AI]->rays.wray[k3][InputData[AI]->column.nj]) + conj(InputData[AI]->rays.wray[k3][nj2])*dzb;
        w1n1 =      InputData[AI]->rays.wray[k1][1]          -      InputData[AI]->rays.wray[k1][nj1] *dza;
        w2n1 =      InputData[AI]->rays.wray[k2][1]          -      InputData[AI]->rays.wray[k2][nj1] *dza;
        w3cn1= conj(InputData[AI]->rays.wray[k3][1])         - conj(InputData[AI]->rays.wray[k3][nj1])*dza;

        w11 = (0.03125*InputData[AI]->lfield.va2[InputData[AI]->column.nj]
             -0.0625*WI*AK*InputData[AI]->lfield.b1[InputData[AI]->column.nj])*w1nj*w3cnj
             -0.25*AK*(flag.adm1*InputData[AI]->dfield.wd1[InputData[AI]->column.nj]
                      +flag.afm1*InputData[AI]->dfield.wf1[InputData[AI]->column.nj]
                      +flag.ahm1*InputData[AI]->dfield.wh1[InputData[AI]->column.nj])*w3cnj
             +0.125*(flag.ade1*InputData[AI]->dfield.wd1[InputData[AI]->column.nj]
                    +flag.afe1*InputData[AI]->dfield.wf1[InputData[AI]->column.nj]
                    +flag.ahe1*InputData[AI]->dfield.wh1[InputData[AI]->column.nj])*w3cnj
             +0.125*AK*(flag.adm3*InputData[AI]->dfield.wd1c[InputData[AI]->column.nj]
                       +flag.afm3*InputData[AI]->dfield.wf1c[InputData[AI]->column.nj]
                       +flag.ahm3*InputData[AI]->dfield.wh1c[InputData[AI]->column.nj])*w1nj
             +0.0625*(flag.ade3*InputData[AI]->dfield.wd1c[InputData[AI]->column.nj]
                     +flag.afe3*InputData[AI]->dfield.wf1c[InputData[AI]->column.nj]
                     +flag.ahe3*InputData[AI]->dfield.wh1c[InputData[AI]->column.nj])*w1nj;

        w12 = (0.03125*InputData[AI]->lfield.va2[1]
             -0.0625*WI*AK*InputData[AI]->lfield.b1[1])*InputData[AI]->rays.wray[k1][1]*w3cn1
             -0.25*AK*(flag.adm1*InputData[AI]->dfield.wd1[1]
                      +flag.afm1*InputData[AI]->dfield.wf1[1]
                      +flag.ahm1*InputData[AI]->dfield.wh1[1])*w3cn1
             +0.125*(flag.ade1*InputData[AI]->dfield.wd1[1]
                    +flag.afe1*InputData[AI]->dfield.wf1[1]
                    +flag.ahe1*InputData[AI]->dfield.wh1[1])*w3cn1
             +0.125*AK*(flag.adm3*InputData[AI]->dfield.wd1c[1]
                       +flag.afm3*InputData[AI]->dfield.wf1c[1]
                       +flag.ahm3*InputData[AI]->dfield.wh1c[1])*w1n1
             +0.0625*(flag.ade3*InputData[AI]->dfield.wd1c[1]
                     +flag.afe3*InputData[AI]->dfield.wf1c[1]
                     +flag.ahe3*InputData[AI]->dfield.wh1c[1])*w1n1;

        wc = w11*w2nj-w12*w2n1*InputData[AI]->rays.wac[nj1]
            *sqrt(InputData[AI]->lfield.va[1]/InputData[AI]->lfield.va[InputData[AI]->column.nj]);
    }

    for(j=1; j <= InputData[AI]->column.nj; ++j)
    {
        j1   = InputData[AI]->column.nj+j;
        j2   = InputData[AI]->column.nj+j1;
        vx1  = InputData[AI]->lfield.va1[j];
        vx2  = InputData[AI]->lfield.va2[j];
        bx1  = InputData[AI]->lfield.b1[j];

        w10  =      InputData[AI]->rays.wray[k1][ j];
        w11  =      InputData[AI]->rays.wray[k1][j1];
        w12  =      InputData[AI]->rays.wray[k1][j2];
        w20  =      InputData[AI]->rays.wray[k2][ j];
        w21  =      InputData[AI]->rays.wray[k2][j1];
        w22  =      InputData[AI]->rays.wray[k2][j2];
        w3c0 = conj(InputData[AI]->rays.wray[k3][ j]);
        w3c1 = conj(InputData[AI]->rays.wray[k3][j1]);
        w3c2 = conj(InputData[AI]->rays.wray[k3][j2]);
        wac0 =      InputData[AI]->rays.wac[j];
        wac1 =      InputData[AI]->rays.wac[j1];
        wac2 =      InputData[AI]->rays.wac[j2];
        wd   = InputData[AI]->dfield.wd1[j];
        wdc  = InputData[AI]->dfield.wd1c[j];
        wf   = InputData[AI]->dfield.wf1[j];
        wfc  = InputData[AI]->dfield.wf1c[j];
        wh   = InputData[AI]->dfield.wh1[j];
        whc  = InputData[AI]->dfield.wh1c[j];

        wc1 =  0.5*wac1*w11*w21*w3c1+3.*vx2*vx2*wac0*w10*w20*w3c0/64.;
        wc2 =  0.0625*WI*AK*bx1*((wac2*w3c0+wac0*w3c2)*w10*w20
              -2.*wac0*w12*w20*w3c0+2.*(wac1*w10*w20*w3c1-wac0*w11*w21*w3c0));
        wc3 = -0.03125*vx2*((wac2*w3c0+wac0*w3c2)*w10*w20+2.*wac0*w12*w20*w3c0
              +2.*(wac1*w10*w20*w3c1+wac0*w11*w21*w3c0));
        wc4 =  0.03125*vx1*vx2*((wac1*w10*w20+2.*wac0*w11*w20)*w3c0
              +(wac0*w3c1-0.75*vx1*wac0*w3c0)*w10*w20);

        wc5 = (flag.adm1 != 0. || flag.afm1 != 0. || flag.ahm1 != 0.) ?
              0.25*AK*(flag.adm1*wd+flag.afm1*wf+flag.ahm1*wh)
             *((wac2*w20-wac0*w22)*w3c0+(wac0*w3c2+2.*wac1*w3c1)*w20) : W0;

        wc6 = (flag.adm3 != 0. || flag.afm3 != 0. || flag.ahm3 != 0.) ?
             -0.125*AK*(flag.adm3*wdc+flag.afm3*wfc+flag.ahm3*whc)
             *(wac2*w10*w20-2.*(w12*w20+w11*w21)*wac0) : W0;
     
        wc7 = (flag.ade1 != 0. || flag.afe1 != 0. || flag.ahe1 != 0.) ?
              0.125*(flag.ade1*wd+flag.afe1*wf+flag.ahe1*wh)
             *(wac0*((1.5*vx2*w20+(flag.ade2*wd+flag.afe2*wf+flag.ahe2*wh))
             *w3c0+(flag.ade3*wdc+flag.afe3*wfc+flag.ahe3*whc)*w20)
             -((wac2*w20+wac0*w22)* w3c0+(wac0*w3c2+2.*wac1*w3c1)*w20)
             +vx1*((wac1*w20+wac0*w21)*w3c0
             +(w3c1-0.75*vx1*w3c0)*wac0*w20)) : W0;

        wc8 = (flag.ade3 != 0. || flag.afe3 != 0. || flag.ahe3 != 0.) ?
              0.0625*(flag.ade3*wdc+flag.afe3*wfc+flag.ahe3*whc)*(-((wac2*w10
             +2.*wac0*w12)*w20+(2.*w11*w21-1.5*vx2*w10*w20)*wac0)
             +vx1*(wac1*w10+2.*wac0*w11-0.75*vx1*wac0*w10)*w20) : W0;

        InputData[AI]->aux.wspar1[j] = (wc1+wc2+wc3+wc4+wc5+wc6+wc7+wc8)
                       *sqrt(InputData[AI]->lfield.va[j]);
    }

    //  integrate from 1 to InputData[AI]->column.nj

    Integrate_a_Complex_Function
        (InputData[AI]->rays.z, InputData[AI]->aux.wspar1, InputData[AI]->column.nj, InputData[AI]->aux.wint1);

    //  calculate value of integral

    w10 = InputData[AI]->aux.wint1[InputData[AI]->column.nj];

    if(InputData[AI]->zoi.za <= InputData[AI]->focus.zoa)
        w11 = W0;
    else
        w11 = 0.5*sqrt(InputData[AI]->lfield.va[1])
             *InputData[AI]->rays.wac[nj1]*InputData[AI]->rays.wray[k1][nj1]*InputData[AI]->rays.wray[k2][nj1]
             *conj(InputData[AI]->rays.wray[k3][nj1])*dza;

    if(InputData[AI]->focus.zia <= InputData[AI]->zoi.zb)
        w12 = W0;
    else
        w12=  0.5*sqrt(InputData[AI]->lfield.va[InputData[AI]->column.nj])
             *InputData[AI]->rays.wac[nj2]*InputData[AI]->rays.wray[k1][nj2]*InputData[AI]->rays.wray[k2][nj2]
             *conj(InputData[AI]->rays.wray[k3][nj2])*dzb;

    wint = (w10+w11+w12)/sqrt(InputData[AI]->lfield.va[InputData[AI]->column.nj]);
    wgabn = wc + wint;

    return wgabn;
}
//---------------------------------------------------------------------------
void Set_Deflection_Flags (int k1, int k2, int k3, int k4, int k5)
{
    flag.adm1 = flag.ade1 = flag.afm1 = flag.afe1 = flag.ahm1 = flag.ahe1 = 0.;
    flag.adm2 = flag.ade2 = flag.afm2 = flag.afe2 = flag.ahm2 = flag.ahe2 = 0.;
    flag.adm3 = flag.ade3 = flag.afm3 = flag.afe3 = flag.ahm3 = flag.ahe3 = 0.;
    flag.adm4 = flag.ade4 = flag.afm4 = flag.afe4 = flag.ahm4 = flag.ahe4 = 0.;
    flag.adm5 = flag.ade5 = flag.afm5 = flag.afe5 = flag.ahm5 = flag.ahe5 = 0.;

    switch (k1)
    {
        case 3: if(InputData[AI]->type.nmain == "magdef") flag.adm1 = 1.;
                if(InputData[AI]->type.nmain == "eledef") flag.ade1 = 1.;
                break;

        case 4: if(InputData[AI]->type.nsub == "magdef")  flag.afm1 = 1.;
                if(InputData[AI]->type.nsub == "eledef")  flag.afe1 = 1.;
                break;

        case 5: if(InputData[AI]->type.ntert == "magdef") flag.ahm1 = 1.;
                if(InputData[AI]->type.ntert == "eledef") flag.ahe1 = 1.;
                break;
    }

    switch (k2)
    {
        case 3: if(InputData[AI]->type.nmain == "magdef") flag.adm2 = 1.;
                if(InputData[AI]->type.nmain == "eledef") flag.ade2 = 1.;
                break;

        case 4: if(InputData[AI]->type.nsub == "magdef")  flag.afm2 = 1.;
                if(InputData[AI]->type.nsub == "eledef")  flag.afe2 = 1.;
                break;

        case 5: if(InputData[AI]->type.ntert == "magdef") flag.ahm2 = 1.;
                if(InputData[AI]->type.ntert == "eledef") flag.ahe2 = 1.;
                break;
    }

    switch (k3)
    {
        case 3: if(InputData[AI]->type.nmain == "magdef") flag.adm3 = 1.;
                if(InputData[AI]->type.nmain == "eledef") flag.ade3 = 1.;
                break;

        case 4: if(InputData[AI]->type.nsub == "magdef")  flag.afm3 = 1.;
                if(InputData[AI]->type.nsub == "eledef")  flag.afe3 = 1.;
                break;

        case 5: if(InputData[AI]->type.ntert == "magdef") flag.ahm3 = 1.;
                if(InputData[AI]->type.ntert == "eledef") flag.ahe3 = 1.;
                break;
    }

    switch (k4)
    {
        case 3: if(InputData[AI]->type.nmain == "magdef") flag.adm4 = 1.;
                if(InputData[AI]->type.nmain == "eledef") flag.ade4 = 1.;
                break;

        case 4: if(InputData[AI]->type.nsub == "magdef")  flag.afm4 = 1.;
                if(InputData[AI]->type.nsub == "eledef")  flag.afe4 = 1.;
                break;

        case 5: if(InputData[AI]->type.ntert == "magdef") flag.ahm4 = 1.;
                if(InputData[AI]->type.ntert == "eledef") flag.ahe4 = 1.;
                break;
    }

    switch (k5)
    {
        case 3: if(InputData[AI]->type.nmain == "magdef") flag.adm5 = 1.;
                if(InputData[AI]->type.nmain == "eledef") flag.ade5 = 1.;
                break;

        case 4: if(InputData[AI]->type.nsub == "magdef")  flag.afm5 = 1.;
                if(InputData[AI]->type.nsub == "eledef")  flag.afe5 = 1.;
                break;

        case 5: if(InputData[AI]->type.ntert == "magdef") flag.ahm5 = 1.;
                if(InputData[AI]->type.ntert == "eledef") flag.ahe5 = 1.;
                break;
    }
}
//---------------------------------------------------------------------------
void Compute_Fourfold_3rd_Order_Geo_AB_Coefs()
{
    int i, j, k, index[6];

    InputData[AI]->ListBox1->Items->Add
    ("Computing fourfold aberration coefficients");
    InputData[AI]->ListBox1->Update();

    //  do loop for all the combination of the fourfold aberration coefficients

    for(i=1; i <= 5; ++i)   if(InputData[AI]->rays.present[i])
        for(j=1; j <= 5; ++j)  if(InputData[AI]->rays.present[j])
            for(k=1; k <= 5; ++k) if(InputData[AI]->rays.present[k])
            {
                Sort_Dummy_Arguments (i, j, k, 0, 0, index, 1, 3);

                if(flag.i4[index[1]][index[2]][index[3]] == 0) continue;

                InputData[AI]->abers.wab4[index[1]][index[2]][index[3]] +=
                    Fourfold_3rd_Order_Geo_AB_Coefs(i, j, k);
            }
}
//---------------------------------------------------------------------------
Complex Fourfold_3rd_Order_Geo_AB_Coefs(int k1, int k2, int k3)
{
    int    j;
    Complex wfabn;
 
    Set_Deflection_Flags(0, 0, k3, 0, 0);

    //  calculate aberration integrand

    for(j=1; j <= InputData[AI]->column.nj; ++j)
        InputData[AI]->aux.wspar1[j] = 3.*InputData[AI]->rays.wac[j]
                       *conj(InputData[AI]->rays.wray[k1][j])*conj(InputData[AI]->rays.wray[k2][j])
                       *(AK*(flag.adm3*InputData[AI]->dfield.wd3[j]
                            +flag.afm3*InputData[AI]->dfield.wf3[j]
                            +flag.ahm3*InputData[AI]->dfield.wh3[j])
                       +0.5*(flag.ade3*InputData[AI]->dfield.wd3[j]
                            +flag.afe3*InputData[AI]->dfield.wf3[j]
                            +flag.ahe3*InputData[AI]->dfield.wh3[j]))*sqrt(InputData[AI]->lfield.va[j]);

    //  integrate from 1 to InputData[AI]->column.nj

    Integrate_a_Complex_Function
        (InputData[AI]->rays.z, InputData[AI]->aux.wspar1, InputData[AI]->column.nj, InputData[AI]->aux.wint1);

    //  calculate value of fourfold ab coefficient

    wfabn = InputData[AI]->aux.wint1[InputData[AI]->column.nj]/sqrt(InputData[AI]->lfield.va[InputData[AI]->column.nj]);

    return wfabn;
}
//---------------------------------------------------------------------------
void  Compute_1st_Order_Chro_AB_Coefs()
{
    int i;

    InputData[AI]->ListBox1->Items->Add
    ("Computing chromatic aberration coefficients");
    InputData[AI]->ListBox1->Update();

    //  do loop for all the combination of chromatic aberration coefficients

    for(i=1; i <= 5; ++i) if(InputData[AI]->rays.present[i])
        InputData[AI]->abers.wabc[i] = First_Order_Chro_AB_Coefs(i, 0);

    //  set the imaginary part of axial chromatic aberration to zero

    InputData[AI]->abers.wabc[1] = Complex (real(InputData[AI]->abers.wabc[1]), 0.);
}
//---------------------------------------------------------------------------
Complex First_Order_Chro_AB_Coefs(int k1, int asy)
{
    int     nj1, nj2, j, j1;
    double  vx1, bx0, bx1, ame;
    Complex wac0, wac1, w10, w11, w12, wcabn;

    //  set various parameters

    nj1 = InputData[AI]->column.nj+1;
    nj2 = 2*InputData[AI]->column.nj;

    Set_Deflection_Flags (k1, 0, 0, 0, 0);

    //  calculate integrand

    wcabn = W0;
    for(j=1; j <= InputData[AI]->column.nj; ++j)
    {
        j1   = InputData[AI]->column.nj+j;
        vx1  = InputData[AI]->lfield.va1[j];
        bx0  = InputData[AI]->lfield.b[j];
        bx1  = InputData[AI]->lfield.b1[j];
        w10  = InputData[AI]->rays.wray[k1][ j];
        w11  = InputData[AI]->rays.wray[k1][j1];
        wac0 = InputData[AI]->rays.wac[ j];
        wac1 = InputData[AI]->rays.wac[j1];

        if(asy == 0)
            InputData[AI]->aux.wspar1[j] = ( -0.5*wac1*w11+0.125*vx1*(wac1*w10+wac0*w11)
                            -0.1875*vx1*vx1*wac0*w10
                            -0.25*(flag.ade1*InputData[AI]->dfield.wd1[j]
                                  +flag.afe1*InputData[AI]->dfield.wf1[j]
                                  +flag.ahe1*InputData[AI]->dfield.wh1[j])*wac0 )
                            /sqrt(InputData[AI]->lfield.va[j]);
        else
            InputData[AI]->aux.wspar1[j] = ( -wac1*w11+0.5*vx1*wac0*w11
                              -0.5*WI*AK*(bx0/sqrt(InputData[AI]->lfield.va[j])*w11
                              +0.5*bx1*w10)*wac0
                              -0.5*AK*(flag.adm1*InputData[AI]->dfield.wd1[j]+
                                      +flag.afm1*InputData[AI]->dfield.wf1[j])*wac0 )
                            /sqrt(InputData[AI]->lfield.va[j]);
    }

    //  integrate from 1 to InputData[AI]->column.nj

    Integrate_a_Complex_Function
        (InputData[AI]->rays.z, InputData[AI]->aux.wspar1, InputData[AI]->column.nj, InputData[AI]->aux.wint1);

    //  set value of integral

    w10 = InputData[AI]->aux.wint1[InputData[AI]->column.nj]*sqrt(InputData[AI]->lfield.va[InputData[AI]->column.nj]);

    w11 = w12 = W0;

    ame = (asy == 0) ? -0.5 : -1;
    if(InputData[AI]->zoi.za > InputData[AI]->focus.zoa)
        w11 = ame*InputData[AI]->rays.wac[nj1]*InputData[AI]->rays.wray[k1][nj1]*(InputData[AI]->zoi.za-InputData[AI]->focus.zoa)
             *sqrt(InputData[AI]->lfield.va[InputData[AI]->column.nj]/InputData[AI]->lfield.va[1]);

    if(InputData[AI]->focus.zia > InputData[AI]->zoi.zb)
        w12 = ame*InputData[AI]->rays.wac[nj2]*InputData[AI]->rays.wray[k1][nj2]*(InputData[AI]->focus.zia-InputData[AI]->zoi.zb);

    wcabn = w10+w11+w12;

    return wcabn;
}
//---------------------------------------------------------------------------
void Compute_Primary_AB_At_Corner_Of_Image_Plane ()
{
  if(InputData[AI]->focus.alpha == 0.)
      InputData[AI]->focus.alpha = InputData[AI]->focus.alpha_o/fabs(InputData[AI]->parpro.mag)*sqrt(InputData[AI]->aux.v_object/InputData[AI]->aux.v_image);
  else
      InputData[AI]->focus.alpha_o = InputData[AI]->focus.alpha*fabs(InputData[AI]->parpro.mag)*sqrt(InputData[AI]->aux.v_image/InputData[AI]->aux.v_object);

  if(InputData[AI]->focus.fb == 0.)
      InputData[AI]->focus.fb  = InputData[AI]->focus.fb_o *fabs(InputData[AI]->parpro.mag);
  else
      InputData[AI]->focus.fb_o  = InputData[AI]->focus.fb /fabs(InputData[AI]->parpro.mag);

  Set_Parameters_At_Corner ();

  Set_Ordinary_3rd_Order_Geo_AB_At_Corner ();

  Set_1st_Order_Chro_AB_At_Corner ();

  Set_Fourfold_3rd_Order_Geo_AB_At_Corner ();

  Set_Overall_Primary_AB ();
}
//---------------------------------------------------------------------------
void Set_Parameters_At_Corner ()
{
  double s2;

  s2 = sqrt(2.0);

  InputData[AI]->corn.al = InputData[AI]->focus.alpha;
  InputData[AI]->corn.rb = InputData[AI]->focus.fb/s2;
  InputData[AI]->corn.rm = InputData[AI]->focus.fm/s2;
  InputData[AI]->corn.rs = InputData[AI]->focus.fs/s2;
  InputData[AI]->corn.rt = InputData[AI]->focus.ft/s2;
  InputData[AI]->corn.dvv= InputData[AI]->focus.dv/InputData[AI]->lfield.va[InputData[AI]->column.nj];

  InputData[AI]->corn.al2  = InputData[AI]->corn.al*InputData[AI]->corn.al;
  InputData[AI]->corn.al3  = InputData[AI]->corn.al*InputData[AI]->corn.al2;
  InputData[AI]->corn.rm2  = InputData[AI]->corn.rm*InputData[AI]->corn.rm;
  InputData[AI]->corn.rm3  = InputData[AI]->corn.rm*InputData[AI]->corn.rm2;
  InputData[AI]->corn.rs2  = InputData[AI]->corn.rs*InputData[AI]->corn.rs;
  InputData[AI]->corn.rs3  = InputData[AI]->corn.rs*InputData[AI]->corn.rs2;
  InputData[AI]->corn.rt2  = InputData[AI]->corn.rt*InputData[AI]->corn.rt;
  InputData[AI]->corn.rt3  = InputData[AI]->corn.rt*InputData[AI]->corn.rt2;
  InputData[AI]->corn.rb2  = InputData[AI]->corn.rb*InputData[AI]->corn.rb;
  InputData[AI]->corn.rb3  = InputData[AI]->corn.rb*InputData[AI]->corn.rb2;

  InputData[AI]->corn.a2m  = InputData[AI]->corn.al2*InputData[AI]->corn.rm;
  InputData[AI]->corn.a2s  = InputData[AI]->corn.al2*InputData[AI]->corn.rs;
  InputData[AI]->corn.a2t  = InputData[AI]->corn.al2*InputData[AI]->corn.rt;
  InputData[AI]->corn.a2b  = InputData[AI]->corn.al2*InputData[AI]->corn.rb;

  InputData[AI]->corn.am2  = InputData[AI]->corn.al*InputData[AI]->corn.rm2;
  InputData[AI]->corn.as2  = InputData[AI]->corn.al*InputData[AI]->corn.rs2;
  InputData[AI]->corn.at2  = InputData[AI]->corn.al*InputData[AI]->corn.rt2;
  InputData[AI]->corn.ab2  = InputData[AI]->corn.al*InputData[AI]->corn.rb2;

  InputData[AI]->corn.ams  = InputData[AI]->corn.al*InputData[AI]->corn.rm*InputData[AI]->corn.rs;
  InputData[AI]->corn.amt  = InputData[AI]->corn.al*InputData[AI]->corn.rm*InputData[AI]->corn.rt;
  InputData[AI]->corn.amb  = InputData[AI]->corn.al*InputData[AI]->corn.rm*InputData[AI]->corn.rb;
  InputData[AI]->corn.ast  = InputData[AI]->corn.al*InputData[AI]->corn.rs*InputData[AI]->corn.rt;
  InputData[AI]->corn.asb  = InputData[AI]->corn.al*InputData[AI]->corn.rs*InputData[AI]->corn.rb;
  InputData[AI]->corn.atb  = InputData[AI]->corn.al*InputData[AI]->corn.rt*InputData[AI]->corn.rb;

  InputData[AI]->corn.rm2s = InputData[AI]->corn.rm2*InputData[AI]->corn.rs;
  InputData[AI]->corn.rms2 = InputData[AI]->corn.rm*InputData[AI]->corn.rs2;
  InputData[AI]->corn.rm2t = InputData[AI]->corn.rm2*InputData[AI]->corn.rt;
  InputData[AI]->corn.rmt2 = InputData[AI]->corn.rm*InputData[AI]->corn.rt2;
  InputData[AI]->corn.rm2b = InputData[AI]->corn.rm2*InputData[AI]->corn.rb;
  InputData[AI]->corn.rmb2 = InputData[AI]->corn.rm*InputData[AI]->corn.rb2;

  InputData[AI]->corn.rs2t = InputData[AI]->corn.rs2*InputData[AI]->corn.rt;
  InputData[AI]->corn.rst2 = InputData[AI]->corn.rs*InputData[AI]->corn.rt2;
  InputData[AI]->corn.rs2b = InputData[AI]->corn.rs2*InputData[AI]->corn.rb;
  InputData[AI]->corn.rsb2 = InputData[AI]->corn.rs*InputData[AI]->corn.rb2;
  InputData[AI]->corn.rt2b = InputData[AI]->corn.rt2*InputData[AI]->corn.rb;
  InputData[AI]->corn.rtb2 = InputData[AI]->corn.rt*InputData[AI]->corn.rb2;

  InputData[AI]->corn.rmst = InputData[AI]->corn.rm*InputData[AI]->corn.rs*InputData[AI]->corn.rt;
  InputData[AI]->corn.rmsb = InputData[AI]->corn.rm*InputData[AI]->corn.rs*InputData[AI]->corn.rb;
  InputData[AI]->corn.rmtb = InputData[AI]->corn.rm*InputData[AI]->corn.rt*InputData[AI]->corn.rb;
  InputData[AI]->corn.rstb = InputData[AI]->corn.rs*InputData[AI]->corn.rt*InputData[AI]->corn.rb;
}
//---------------------------------------------------------------------------
void Set_Ordinary_3rd_Order_Geo_AB_At_Corner ()
{
  double s5;

  s5 = sqrt(5.0);

  //  calculate the normal aberration values

  //   - spherical aberration -

  InputData[AI]->abers.abn[ 1] = 0.5*abs(InputData[AI]->abers.wabn[1][1][1])*InputData[AI]->corn.al3;

  //  - coma -

  InputData[AI]->abers.abn[ 2] = s5*abs(InputData[AI]->abers.wabn[1][1][3])*InputData[AI]->corn.a2m;
  InputData[AI]->abers.abn[ 3] = s5*abs(InputData[AI]->abers.wabn[1][1][4])*InputData[AI]->corn.a2s;
  InputData[AI]->abers.abn[ 4] = s5*abs(InputData[AI]->abers.wabn[1][1][5])*InputData[AI]->corn.a2t;
  InputData[AI]->abers.abn[ 5] = s5*abs(InputData[AI]->abers.wabn[1][1][2])*InputData[AI]->corn.a2b;

  //  - field curvature -

  InputData[AI]->abers.abn[ 6] = 2.*abs(InputData[AI]->abers.wabn[1][3][3])*InputData[AI]->corn.am2;
  InputData[AI]->abers.abn[ 7] = 2.*abs(InputData[AI]->abers.wabn[1][4][4])*InputData[AI]->corn.as2;
  InputData[AI]->abers.abn[ 8] = 2.*abs(InputData[AI]->abers.wabn[1][5][5])*InputData[AI]->corn.at2;
  InputData[AI]->abers.abn[ 9] = 2.*abs(InputData[AI]->abers.wabn[1][2][2])*InputData[AI]->corn.ab2;

  InputData[AI]->abers.abn[10] = 4.*abs(InputData[AI]->abers.wabn[1][3][4])*InputData[AI]->corn.ams;
  InputData[AI]->abers.abn[11] = 4.*abs(InputData[AI]->abers.wabn[1][3][5])*InputData[AI]->corn.amt;
  InputData[AI]->abers.abn[12] = 4.*abs(InputData[AI]->abers.wabn[1][3][2])*InputData[AI]->corn.amb;
  InputData[AI]->abers.abn[13] = 4.*abs(InputData[AI]->abers.wabn[1][4][5])*InputData[AI]->corn.ast;
  InputData[AI]->abers.abn[14] = 4.*abs(InputData[AI]->abers.wabn[1][4][2])*InputData[AI]->corn.asb;
  InputData[AI]->abers.abn[15] = 4.*abs(InputData[AI]->abers.wabn[1][5][2])*InputData[AI]->corn.atb;

  //  - astigmatism -

  InputData[AI]->abers.abn[16] = 2.*abs(InputData[AI]->abers.wabn[3][3][1])*InputData[AI]->corn.am2;
  InputData[AI]->abers.abn[17] = 2.*abs(InputData[AI]->abers.wabn[4][4][1])*InputData[AI]->corn.as2;
  InputData[AI]->abers.abn[18] = 2.*abs(InputData[AI]->abers.wabn[5][5][1])*InputData[AI]->corn.at2;
  InputData[AI]->abers.abn[19] = 2.*abs(InputData[AI]->abers.wabn[2][2][1])*InputData[AI]->corn.ab2;
  InputData[AI]->abers.abn[20] = 2.*abs(InputData[AI]->abers.wabn[3][4][1])*InputData[AI]->corn.ams;
  InputData[AI]->abers.abn[21] = 2.*abs(InputData[AI]->abers.wabn[3][5][1])*InputData[AI]->corn.amt;
  InputData[AI]->abers.abn[22] = 2.*abs(InputData[AI]->abers.wabn[3][2][1])*InputData[AI]->corn.amb;
  InputData[AI]->abers.abn[23] = 2.*abs(InputData[AI]->abers.wabn[4][5][1])*InputData[AI]->corn.ast;
  InputData[AI]->abers.abn[24] = 2.*abs(InputData[AI]->abers.wabn[4][2][1])*InputData[AI]->corn.asb;
  InputData[AI]->abers.abn[25] = 2.*abs(InputData[AI]->abers.wabn[5][2][1])*InputData[AI]->corn.atb;

  //  - distortion -

  InputData[AI]->abers.abn[26] = abs(InputData[AI]->abers.wabn[3][3][3])*InputData[AI]->corn.rm3;
  InputData[AI]->abers.abn[27] = abs(InputData[AI]->abers.wabn[4][4][4])*InputData[AI]->corn.rs3;
  InputData[AI]->abers.abn[28] = abs(InputData[AI]->abers.wabn[5][5][5])*InputData[AI]->corn.rt3;
  InputData[AI]->abers.abn[29] = abs(InputData[AI]->abers.wabn[2][2][2])*InputData[AI]->corn.rb3;

  InputData[AI]->abers.abn[30] = abs2(InputData[AI]->abers.wabn[3][3][4], InputData[AI]->abers.wabn[3][4][3])*InputData[AI]->corn.rm2s;
  InputData[AI]->abers.abn[31] = abs2(InputData[AI]->abers.wabn[3][4][4], InputData[AI]->abers.wabn[4][4][3])*InputData[AI]->corn.rms2;
  InputData[AI]->abers.abn[32] = abs2(InputData[AI]->abers.wabn[3][3][5], InputData[AI]->abers.wabn[3][5][3])*InputData[AI]->corn.rm2t;
  InputData[AI]->abers.abn[33] = abs2(InputData[AI]->abers.wabn[3][5][5], InputData[AI]->abers.wabn[5][5][3])*InputData[AI]->corn.rmt2;
  InputData[AI]->abers.abn[34] = abs(InputData[AI]->abers.wabn[3][3][2])*InputData[AI]->corn.rm2b;
  InputData[AI]->abers.abn[35] = abs(InputData[AI]->abers.wabn[3][2][3])*InputData[AI]->corn.rm2b;
  InputData[AI]->abers.abn[36] = abs2(InputData[AI]->abers.wabn[3][2][2], InputData[AI]->abers.wabn[2][2][3])*InputData[AI]->corn.rmb2;
  InputData[AI]->abers.abn[37] = abs2(InputData[AI]->abers.wabn[4][4][5], InputData[AI]->abers.wabn[4][5][4])*InputData[AI]->corn.rs2t;
  InputData[AI]->abers.abn[38] = abs2(InputData[AI]->abers.wabn[4][5][5], InputData[AI]->abers.wabn[5][5][4])*InputData[AI]->corn.rst2;
  InputData[AI]->abers.abn[39] = abs (InputData[AI]->abers.wabn[4][4][2])*InputData[AI]->corn.rs2b;
  InputData[AI]->abers.abn[40] = abs (InputData[AI]->abers.wabn[4][2][4])*InputData[AI]->corn.rs2b;
  InputData[AI]->abers.abn[41] = abs2(InputData[AI]->abers.wabn[4][2][2], InputData[AI]->abers.wabn[2][2][4])*InputData[AI]->corn.rsb2;
  InputData[AI]->abers.abn[42] = abs (InputData[AI]->abers.wabn[5][5][2])*InputData[AI]->corn.rt2b;
  InputData[AI]->abers.abn[43] = abs (InputData[AI]->abers.wabn[5][2][5])*InputData[AI]->corn.rt2b;
  InputData[AI]->abers.abn[44] = abs2(InputData[AI]->abers.wabn[5][2][2], InputData[AI]->abers.wabn[2][2][5])*InputData[AI]->corn.rtb2;
  InputData[AI]->abers.abn[45] = abs3(InputData[AI]->abers.wabn[3][4][5], InputData[AI]->abers.wabn[3][5][4],
                       InputData[AI]->abers.wabn[4][5][3])*InputData[AI]->corn.rmst;
  InputData[AI]->abers.abn[46] = abs3(InputData[AI]->abers.wabn[3][4][2], InputData[AI]->abers.wabn[3][2][4],
                       InputData[AI]->abers.wabn[4][2][3])*InputData[AI]->corn.rmsb;
  InputData[AI]->abers.abn[47] = abs3(InputData[AI]->abers.wabn[3][5][2], InputData[AI]->abers.wabn[3][2][5],
                       InputData[AI]->abers.wabn[5][2][3])*InputData[AI]->corn.rmtb;
  InputData[AI]->abers.abn[48] = abs3(InputData[AI]->abers.wabn[4][5][2], InputData[AI]->abers.wabn[4][2][5],
                       InputData[AI]->abers.wabn[5][2][4])*InputData[AI]->corn.rstb;
}
//---------------------------------------------------------------------------
void Set_Fourfold_3rd_Order_Geo_AB_At_Corner ()

{
  double s5;

  s5 = sqrt(5.0);

  //  calculate the 4-fold aberration values

  // - no spherical coefficients

  InputData[AI]->abers.ab4[ 1] = -1.;

  //  - coma -

  InputData[AI]->abers.ab4[ 2] = s5*abs(InputData[AI]->abers.wab4[1][1][3])*InputData[AI]->corn.a2m;
  InputData[AI]->abers.ab4[ 3] = s5*abs(InputData[AI]->abers.wab4[1][1][4])*InputData[AI]->corn.a2s;
  InputData[AI]->abers.ab4[ 4] = s5*abs(InputData[AI]->abers.wab4[1][1][5])*InputData[AI]->corn.a2t;
  InputData[AI]->abers.ab4[ 5] = -1.;

  //  - no field curvature -

  InputData[AI]->abers.ab4[ 6] = -1.;
  InputData[AI]->abers.ab4[ 7] = -1.;
  InputData[AI]->abers.ab4[ 8] = -1.;
  InputData[AI]->abers.ab4[ 9] = -1.;
  InputData[AI]->abers.ab4[10] = -1.;
  InputData[AI]->abers.ab4[11] = -1.;
  InputData[AI]->abers.ab4[12] = -1.;
  InputData[AI]->abers.ab4[13] = -1.;
  InputData[AI]->abers.ab4[14] = -1.;
  InputData[AI]->abers.ab4[15] = -1.;

  //  - astigmatism -

  InputData[AI]->abers.ab4[16] = 2.*abs(InputData[AI]->abers.wab4[1][3][3])*InputData[AI]->corn.am2;
  InputData[AI]->abers.ab4[17] = 2.*abs(InputData[AI]->abers.wab4[1][4][4])*InputData[AI]->corn.as2;
  InputData[AI]->abers.ab4[18] = 2.*abs(InputData[AI]->abers.wab4[1][5][5])*InputData[AI]->corn.at2;
  InputData[AI]->abers.ab4[19] = -1.;
  InputData[AI]->abers.ab4[20] = 2.*abs(InputData[AI]->abers.wab4[1][3][4])*InputData[AI]->corn.ams;
  InputData[AI]->abers.ab4[21] = 2.*abs(InputData[AI]->abers.wab4[1][3][5])*InputData[AI]->corn.amt;
  InputData[AI]->abers.ab4[22] = 2.*abs(InputData[AI]->abers.wab4[1][3][2])*InputData[AI]->corn.amb;
  InputData[AI]->abers.ab4[23] = 2.*abs(InputData[AI]->abers.wab4[1][4][5])*InputData[AI]->corn.ast;
  InputData[AI]->abers.ab4[24] = 2.*abs(InputData[AI]->abers.wab4[1][4][2])*InputData[AI]->corn.asb;
  InputData[AI]->abers.ab4[25] = 2.*abs(InputData[AI]->abers.wab4[1][5][2])*InputData[AI]->corn.atb;

  //  - distortion -

  InputData[AI]->abers.ab4[26] = abs(InputData[AI]->abers.wab4[3][3][3])*InputData[AI]->corn.rm3;
  InputData[AI]->abers.ab4[27] = abs(InputData[AI]->abers.wab4[4][4][4])*InputData[AI]->corn.rs3;
  InputData[AI]->abers.ab4[28] = abs(InputData[AI]->abers.wab4[5][5][5])*InputData[AI]->corn.rt3;
  InputData[AI]->abers.ab4[29] = -1.;
  InputData[AI]->abers.ab4[30] = abs(InputData[AI]->abers.wab4[3][3][4])*InputData[AI]->corn.rm2s;
  InputData[AI]->abers.ab4[31] = abs(InputData[AI]->abers.wab4[3][4][4])*InputData[AI]->corn.rms2;
  InputData[AI]->abers.ab4[32] = abs(InputData[AI]->abers.wab4[3][3][5])*InputData[AI]->corn.rm2t;
  InputData[AI]->abers.ab4[33] = abs(InputData[AI]->abers.wab4[3][5][5])*InputData[AI]->corn.rmt2;
  InputData[AI]->abers.ab4[34] = abs(InputData[AI]->abers.wab4[3][3][2])*InputData[AI]->corn.rm2b;
  InputData[AI]->abers.ab4[35] = -1.;
  InputData[AI]->abers.ab4[36] = abs(InputData[AI]->abers.wab4[3][2][2])*InputData[AI]->corn.rmb2;
  InputData[AI]->abers.ab4[37] = abs(InputData[AI]->abers.wab4[4][4][5])*InputData[AI]->corn.rs2t;
  InputData[AI]->abers.ab4[38] = abs(InputData[AI]->abers.wab4[4][5][5])*InputData[AI]->corn.rst2;
  InputData[AI]->abers.ab4[39] = abs(InputData[AI]->abers.wab4[4][4][2])*InputData[AI]->corn.rs2b;
  InputData[AI]->abers.ab4[40] = -1.;
  InputData[AI]->abers.ab4[41] = abs(InputData[AI]->abers.wab4[4][2][2])*InputData[AI]->corn.rsb2;
  InputData[AI]->abers.ab4[42] = abs(InputData[AI]->abers.wab4[5][5][2])*InputData[AI]->corn.rt2b;
  InputData[AI]->abers.ab4[43] = -1.;
  InputData[AI]->abers.ab4[44] = abs(InputData[AI]->abers.wab4[5][2][2])*InputData[AI]->corn.rtb2;
  InputData[AI]->abers.ab4[45] = abs(InputData[AI]->abers.wab4[3][4][5])*InputData[AI]->corn.rmst;
  InputData[AI]->abers.ab4[46] = abs(InputData[AI]->abers.wab4[3][4][2])*InputData[AI]->corn.rmsb;
  InputData[AI]->abers.ab4[47] = abs(InputData[AI]->abers.wab4[3][5][2])*InputData[AI]->corn.rmtb;
  InputData[AI]->abers.ab4[48] = abs(InputData[AI]->abers.wab4[4][5][2])*InputData[AI]->corn.rstb;
}
//---------------------------------------------------------------------------
void Set_1st_Order_Chro_AB_At_Corner ()
{
  //  - chromatic aberration -

  InputData[AI]->abers.cabn[1] = abs(InputData[AI]->abers.wabc[1])*InputData[AI]->corn.al*InputData[AI]->corn.dvv;
  InputData[AI]->abers.cabn[2] = abs(InputData[AI]->abers.wabc[3])*InputData[AI]->corn.rm*InputData[AI]->corn.dvv;
  InputData[AI]->abers.cabn[3] = abs(InputData[AI]->abers.wabc[4])*InputData[AI]->corn.rs*InputData[AI]->corn.dvv;
  InputData[AI]->abers.cabn[4] = abs(InputData[AI]->abers.wabc[5])*InputData[AI]->corn.rt*InputData[AI]->corn.dvv;
  InputData[AI]->abers.cabn[5] = abs(InputData[AI]->abers.wabc[2])*InputData[AI]->corn.rb*InputData[AI]->corn.dvv;
}
//---------------------------------------------------------------------------
void Set_Overall_Primary_AB ()
{
  //  calculate the overall aberration values

  InputData[AI]->abers.abov[1] = InputData[AI]->abers.abn[1];
  InputData[AI]->abers.abon[2] = sumsq(InputData[AI]->abers.abn, 2, 5);
  InputData[AI]->abers.abo4[2] = sumsq(InputData[AI]->abers.ab4, 2, 5);
  InputData[AI]->abers.abov[2] = sqrt(InputData[AI]->abers.abon[2]*InputData[AI]->abers.abon[2]
                  +InputData[AI]->abers.abo4[2]*InputData[AI]->abers.abo4[2]);
  InputData[AI]->abers.abon[3] = sumsq(InputData[AI]->abers.abn, 6, 15);
  InputData[AI]->abers.abo4[3] = 0.;
  InputData[AI]->abers.abov[3] = InputData[AI]->abers.abon[3];
  InputData[AI]->abers.abon[4] = sumsq(InputData[AI]->abers.abn, 16, 25);
  InputData[AI]->abers.abo4[4] = sumsq(InputData[AI]->abers.ab4, 16, 25);
  InputData[AI]->abers.abov[4] = sqrt(InputData[AI]->abers.abon[4]*InputData[AI]->abers.abon[4]
                  +InputData[AI]->abers.abo4[4]*InputData[AI]->abers.abo4[4]);
  InputData[AI]->abers.abon[5] = sumsq(InputData[AI]->abers.abn, 26, 46);
  InputData[AI]->abers.abo4[5] = sumsq(InputData[AI]->abers.ab4, 26, 46);
  InputData[AI]->abers.abov[5] = sqrt(InputData[AI]->abers.abon[5]*InputData[AI]->abers.abon[5]
                  +InputData[AI]->abers.abo4[5]*InputData[AI]->abers.abo4[5]);
  InputData[AI]->abers.abon[6] = sumsq(InputData[AI]->abers.cabn, 1, 5);
  InputData[AI]->abers.abo4[6] = 0.;
  InputData[AI]->abers.abov[6] = InputData[AI]->abers.abon[6];

  InputData[AI]->abers.abon[7] = sqrt(InputData[AI]->abers.abn[9]*InputData[AI]->abers.abn[9]+InputData[AI]->abers.abn[12]*InputData[AI]->abers.abn[12]
                  +InputData[AI]->abers.abn[14]*InputData[AI]->abers.abn[14]+InputData[AI]->abers.abn[15]*InputData[AI]->abers.abn[15]
                  +InputData[AI]->abers.abn[19]*InputData[AI]->abers.abn[19]+InputData[AI]->abers.abn[22]*InputData[AI]->abers.abn[22]
                  +InputData[AI]->abers.abn[24]*InputData[AI]->abers.abn[24]+InputData[AI]->abers.abn[25]*InputData[AI]->abers.abn[25]);
  InputData[AI]->abers.abo4[7] = sqrt(InputData[AI]->abers.ab4[22]*InputData[AI]->abers.ab4[22]+InputData[AI]->abers.ab4[24]*InputData[AI]->abers.ab4[24]
                  +InputData[AI]->abers.ab4[25]*InputData[AI]->abers.ab4[25]);
}
//---------------------------------------------------------------------------
double abs2 (Complex a, Complex b)

{
  double a1, a2, vabs2;

  a1 = abs(a);
  a2 = abs(b);
  vabs2 = sqrt(a1*a1+a2*a2);

  return vabs2;
}
//---------------------------------------------------------------------------
double abs3 (Complex a, Complex b, Complex c)

{
  double  a1, a2, a3, vabs3;

  a1 = abs(a);
  a2 = abs(b);
  a3 = abs(c);
  vabs3 = sqrt(a1*a1+a2*a2+a3*a3);

  return vabs3;
}
//---------------------------------------------------------------------------
double sumsq (double a[], int i, int j)

{
  double s, vsum;
  int   k;

  s = 0.;
  for (k=i; k <= j; ++k)
  {
   if(a[k] < 0.) continue;
   s += a[k]*a[k];
  }
  vsum = sqrt(s);
  return vsum;
}


