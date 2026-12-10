//---------------------------------------------------------------------------
#include <vcl.h>
#include <stdio.h>
#include <math.h>
#pragma hdrstop
#pragma package(smart_init)

#include "AberMain.h"
#include "ChildWin.h"
#include "AberIO.h"
#include "EleLens.h"

//---------------------------------------------------------------------------

//  Constructor performs initialization

EleLens::EleLens():
    zlv  (0.0),
    scalv(0.0),
    nelec(0),
    nv   (0)
{
    FileName = "";
    Title    = "";
    vname    = new String[51];
    vlink    = new String[51];
    vele     = new double[51];
    vele_ini = new double[51];
    vratio   = new double[51];
    elvar    = new int[51];

    zv       = NULL;
    for(int i=0; i <= 50; ++i) unitV[i] = NULL;
}
//---------------------------------------------------------------------------
EleLens::~EleLens()
{
    delete[] vname;
    delete[] vlink;
    delete[] vele;
    delete[] vele_ini;
    delete[] vratio;
    delete[] elvar;
    delete[] zv;
    for(int i=0; i <= 50; ++i) delete[] unitV[i];
}
//---------------------------------------------------------------------------
void EleLens::Read_Ele_Lens_Data (int i, String line)
{
    int    k, vele_index, SubNum, evar = 0;
    double vpot, vr;
    String InDataS[251], message, vl;

    // read data of electrostatic lenses

    SubNum = Set_Substrings(line, InDataS);

    FileName = InDataS[SubNum];

    if( !Check_Valid_Data (InDataS[1])
     || !Check_Valid_Data (InDataS[2]) )

        throw Exception(": Invalid data for electrostatic lens " + IntToStr(i));
    else
    {
        zlv   = InDataS[1].ToDouble()*1.e-3;
        scalv = InDataS[2].ToDouble();
    }


/*
    if(epot.flag)
    {
        for(k=3; k <= SubNum-1; ++k)
            if( !Set_Real_Potentials (InDataS[k], &vpot, &evar, &vr, &vl) )

                throw Exception(": Unknown potential name: " + InDataS[k]
                    +" of electrostatic lens " + IntToStr(i));
            else
            {
                vname [k-2] = InDataS[k];
                vele  [k-2] = vele_ini[k-2] = vpot;
                elvar [k-2] = evar;
                vratio[k-2] = vr;
                vlink [k-2] = vl;
            }
        nelec = SubNum-3;
    }
    else
    {
*/
        vele_index = 0;
        for(k=4; k <= SubNum-1; ++k)
        {
            if( Check_Valid_Data (InDataS[k]) )
            {
                vele [++vele_index] = vele_ini [vele_index] = InDataS[k].ToDouble();
                elvar[  vele_index] = (InDataS[k+1] == 'V') ? 1 : 0;
                vratio[vele_index] = 1.0;
            }
            else if( InDataS[k].Pos('V') && InDataS[k].Length() > 1)
            {
                InDataS[k] = InDataS[k].Delete(InDataS[k].Pos('V'), 1);
                if( Check_Valid_Data (InDataS[k]) )
                {
                    vele [++vele_index] = vele_ini[vele_index] = InDataS[k].ToDouble();
                    elvar[  vele_index] = 1;
                    vratio[vele_index] = 1.0;
                }
                else
                    throw Exception(": Invalid data for electrostatic lens "
                                + IntToStr(i));
            }
            else if(InDataS[k] != 'V')
                throw Exception(": Invalid data for electrostatic lens "
                                + IntToStr(i));
        }
        nelec = vele_index;
//    }
}
//---------------------------------------------------------------------------
int EleLens::Set_Real_Potentials
    (String InDataS, double* vpot, int* evar, double* vratio, String *vlink)
{
/*
    for(int i=1; i <= epot.num; ++i)
        if(InDataS == epot.name[i])
        {
         *vpot = epot.vele[i];
         *evar = (epot.status[i].Pos('V') == 1) ? 1 : 0;

         *vratio= epot.ratio[i];
         *vlink = epot.link[i];

         return 1;
        }
    return 0;
*/
}
//---------------------------------------------------------------------------
void EleLens::Read_unitV (int i)
{
    int    n, j, SubNum;
    char   buff[451];
    FILE*  axv_file;
    String filename, message, line, InDataS[251], buff_str;

    // open axial potential file

//    if(DirName.Length() == 3)
//        filename = DirName + FileName.LowerCase();
//    else
//        filename = DirName + "\\" + FileName.LowerCase();

    filename = FileName.LowerCase();

    axv_file = fopen(filename.c_str(), "r");

    if(axv_file == NULL)
        throw Exception(": Can't open file: " + filename);

//    if(AI > 0)
//    {
//        InputData[AI]->ListBox1->Items->
//                Add("Opening Input File: " + filename);
//        InputData[AI]->ListBox1->Update();
//    }

    //  get Title of electrostatic lens

    fgets(buff, 450, axv_file);
    buff_str = buff;
    Title = Trim(buff_str);

    //  get the number of unit potential values on axis

    n = 0;
    while (fgets(buff, 450, axv_file) != NULL)
    {
        buff_str = buff;
        line = Trim(buff_str);

        SubNum = Set_Substrings(line, InDataS);

        if(SubNum == 1 && InDataS[1] == '1') break;

        if( !line.Pos("e+") && !line.Pos("e-") ) continue;
        else if(SubNum >= 2)
        {
            ++n;

            if(nelec != SubNum-1)
            {
                message = ": Electrostatic Lens " + IntToStr(i)
                         +": Unit V number is not matched with Electrode number defined in File: "
                         + InputData[AI]->Caption;

                throw Exception(message);
            }
        }
    }

    //  set nv = number of unit potential values on axis

    nv = n;


    //  allocate memory for zv[] and unitV[k][]

    zv = new double[nv+1];
    for(j=0; j < nelec+1; ++j) unitV[j] = new double[nv+1];

    rewind(axv_file);


    //  read unit potential distributions

    n = 0;
    while (fgets(buff, 450, axv_file) != NULL)
    {
        buff_str = buff;
        line = Trim(buff_str);
        if(line.Length() == 0) continue;

        SubNum = Set_Substrings(line, InDataS);

        if(SubNum == 1 && InDataS[1] == '1') break;

        if( !line.Pos("e+") && !line.Pos("e-") ) continue;
        else if(SubNum >= 2)
        {
            zv[++n] = InDataS[1].ToDouble()*1.e-3;
            for(j=1; j <= SubNum-1; ++j)
            {
                if( !Check_Valid_Data (InDataS[j+1]) )
                {
                    message = ": Invalid unit V(z) for electrostatic lens " + IntToStr(i);

                    throw Exception(message);
                }

                unitV[j][n] = InDataS[j+1].ToDouble();
            }
        }
    }
    fclose(axv_file);
}
//---------------------------------------------------------------------------
void EleLens::Check_Real_V_At_Ends (int n)
{
    static double vstart[51], vend[51];
    String message;

    vstart[n] = vend[n] = 0.0;
    for(int k=1; k <= nelec; ++k)
    {
        vstart[n] += vele[k]*unitV[k][1];
        vend[n]   += vele[k]*unitV[k][nv];
    }

    if(n >= 2 && fabs( vstart[n] - vend[n-1]) > 1.e-3)
    {
        message = ": The region between Ele. lenses "
                    + IntToStr(n-1) + " and " + IntToStr(n)
                    + " MUST be E. field free";

        throw Exception(message);
    }
}
//---------------------------------------------------------------------------
int EleLens::Check_Ele_Lenses_Overlap(double z_overlap, int ID)
{
    int    i, k, k1, kn;
    double v_overlap, vk_max, eps = 1.e-2;
    double *z_unit, *v_unit;


    //  allocate memory for z_unit[] and v_unit

    z_unit   = new double[nv+1];
    v_unit   = new double[nv+1];

    //  find and check max. value of fabs( v(z_overlap)/vk_max of the
    //  lens for all unit potential distributions,
    //  except the last  one for ID = 1: the first lens, and
    //  except the first one for ID = 2: the second lens


    if(ID == 1)
    {
        k1 = 1;
        kn = nelec-1;
    }
    else
    {
        k1 = 2;
        kn = nelec;
    }
    for(k=k1; k <= kn; ++k)
    {
        for(i=1; i <= nv; ++i)
        {
            z_unit[i] =   zv[i]*scalv + zlv;
            v_unit[i] =   unitV[k][i];
        }

        Set_Unit_Potential_At_Overlap_Point
            (nv, z_unit, v_unit, z_overlap, &v_overlap);

        vk_max = 0.0;
        for(i=1; i <= nv; ++i)
            if( fabs(unitV[k][i]) > vk_max )
         vk_max = fabs(unitV[k][i]);

        if(fabs(v_overlap/vk_max) > eps) return 1;
    }

    delete[] z_unit;
    delete[] v_unit;

    return 0;
}
//---------------------------------------------------------------------------
void EleLens::Set_Unit_Potential_At_Overlap_Point
 (int n_unit, double z_unit[], double v_unit[],
  double z_overlap, double *v_overlap)
{
    int   j, j1, j2, j3, j4;
    double h_j3, x, v0, v1, v2, v3;

    for(j=1; j <= n_unit; ++j)
    {
        if(z_unit[j] < z_overlap) continue;

        j1 = j-2;
        j2 = j-1;
        j3 = j;
        j4 = j+1;
        break;
    }

    h_j3 = z_unit[j3] - z_unit[j2];

    x    = 2.*( z_overlap-z_unit[j3]+ 0.5*h_j3)/h_j3;

    v0 = (-v_unit[j1] + 9.*( v_unit[j2] + v_unit[j3]) - v_unit[j4])/16.;
    v1 = ( v_unit[j1] - 27.*(v_unit[j2] - v_unit[j3]) - v_unit[j4])/48.;
    v2 = ( v_unit[j1] -      v_unit[j2] - v_unit[j3]  + v_unit[j4])/16.;
    v3 = (-v_unit[j1] + 3.*( v_unit[j2] - v_unit[j3]) + v_unit[j4])/48.;

    *v_overlap  = (v0+(v1+(v2+v3*x)*x)*x);
}
//---------------------------------------------------------------------------
void EleLens::Set_Field_Range_Of_Ele_Lens (double* z1, double* z2)
{
    *z1 = zv[1]  * scalv + zlv;
    *z2 = zv[nv] * scalv + zlv;
}
//---------------------------------------------------------------------------
void EleLens::Set_unitV_To_Position
    (int k, double z0[], double v0[])
{
    for(int i=1; i <= nv; ++i)
    {
        z0[i] = zv[i]*scalv + zlv;
        v0[i] = unitV[k][i];
    }
}
//---------------------------------------------------------------------------
String EleLens::Get_FileName()
{
    return FileName.LowerCase();
}
//---------------------------------------------------------------------------
String EleLens::Get_Title()
{
    return Title;
}
//---------------------------------------------------------------------------
double EleLens::Get_zlv()
{
    return zlv;
}
//---------------------------------------------------------------------------
double EleLens::Get_scalv()
{
    return scalv;
}
//---------------------------------------------------------------------------
int EleLens::Get_nelec()
{
    return nelec;
}
//---------------------------------------------------------------------------
String EleLens::Get_vname(int i)
{
    return vname[i];
}
//---------------------------------------------------------------------------
String EleLens::Get_vlink(int i)
{
    return vlink[i];
}
//---------------------------------------------------------------------------
double EleLens::Get_vele(int i)
{
    return vele[i];
}
//---------------------------------------------------------------------------
double EleLens::Get_vele_ini(int i)
{
    return vele_ini[i];
}
//---------------------------------------------------------------------------
double EleLens::Get_vratio(int i)
{
    return vratio[i];
}
//---------------------------------------------------------------------------
int EleLens::Get_elvar(int i)
{
    return elvar[i];
}
//---------------------------------------------------------------------------
int EleLens::Get_nv()
{
    return nv;
}
//---------------------------------------------------------------------------
void EleLens::Set_FileName(String fname)
{
    FileName = fname;
}
//---------------------------------------------------------------------------
void EleLens::Set_zlv(double zp)
{
    zlv = zp;
}
//---------------------------------------------------------------------------
void EleLens::Set_scalv(double sv)
{
    scalv = sv;
}
//---------------------------------------------------------------------------
void EleLens::Set_nelec(int nel)
{
    nelec = nel;
}
//---------------------------------------------------------------------------
void EleLens::Set_vele (int k, double ve)
{
    vele[k] = ve;
}
//---------------------------------------------------------------------------
void EleLens::Set_elvar (int k, int var)
{
    elvar[k] = var;
}


