//---------------------------------------------------------------------------
#include <vcl.h>
#include <stdio.h>
#pragma hdrstop
#pragma package(smart_init)

#include "AberMain.h"
#include "ChildWin.h"
#include "AberIO.h"
#include "MagLens.h"

//---------------------------------------------------------------------------

//  Constructor performs initialization

MagLens::MagLens():
    zlb  (0.0),
    amlb (0.0),
    scalb(0.0),
    ex   (0.0),
    mratio (1.0),
    ntlb (0),
    nb   (0)
{
    FileName = "";
    mlink    = "";
    zb       = NULL;
    b        = NULL;
}
//---------------------------------------------------------------------------
MagLens::~MagLens()
{
    delete[] zb;
    delete[] b;
}
//---------------------------------------------------------------------------
void MagLens::Read_Mag_Lens_Data (int i, String line)
{
    int    SubNum;
    String InDataS[251], message;

    // read data of magnetic lenses

    SubNum = Set_Substrings(line, InDataS);

    FileName = InDataS[SubNum];

    if( !Check_Valid_Data (InDataS[1])
     || !Check_Valid_Data (InDataS[2])
     || !Check_Valid_Data (InDataS[3]) )

        throw Exception(": Invalid data for magnetic lens " + IntToStr(i));
    else
    {
        zlb   = InDataS[1].ToDouble()*1.e-3;
        amlb  = InDataS[2].ToDouble();
        scalb = InDataS[3].ToDouble();

        InputData[AI]->ErrorLineHighlight = 0;
        if( !Check_Valid_Data (InDataS[4]) )
            ntlb = (InDataS[4] == 'V' && InDataS[4].Length() == 1) ? 1 : 0;
        else
            ntlb = InDataS[4].ToInt();

        amlb_ini = amlb;
    }
}
//---------------------------------------------------------------------------
void MagLens::Read_B(int i)
{
    int    n, SubNum;
    char   buff[451];
    FILE*  axb_file;
    String filename, message, line, InDataS[251], buff_str;

    axb_file = NULL;

    // open axial flux density file

//    if(DirName.Length() == 3)
//        filename = DirName + FileName.LowerCase();
//    else
//        filename = DirName + "\\" + FileName.LowerCase();

    filename = FileName.LowerCase();

    axb_file = fopen(filename.c_str(), "r");
    if(axb_file == NULL)
        throw Exception(": Can't open file: " + filename);

//    if(AI > 0)
//    {
//        InputData[AI]->ListBox1->Items->
//                Add("Opening Input File: " + filename);
//        InputData[AI]->ListBox1->Update();
//    }

    //  get Title of magnetic lens

    fgets(buff, 450, axb_file);
    buff_str = buff;
    Title = Trim(buff_str);

    //  get the number of flux density values on axis

    n = 0;
    while (fgets(buff, 450, axb_file) != NULL)
    {
        buff_str = buff;
        line = Trim(buff_str);

        SubNum = Set_Substrings(line, InDataS);

        if(SubNum == 1 && InDataS[1] == '1') break;

        if( !line.Pos("e+") && !line.Pos("e-") ) continue;
        else if(SubNum == 2) ++n;
    }

    //  set nv = number of flux density values on axis

    nb = n;


    //  allocate memory for zb[] and b[]

    zb = new double[nb+1];
    b  = new double[nb+1];

    rewind(axb_file);


    //  read flux density B(z)

    n = 0;
    while (fgets(buff, 450, axb_file) != NULL)
    {
        buff_str = buff;
        line = Trim(buff_str);
        if(line.Length() == 0) continue;

        SubNum = Set_Substrings(line.UpperCase(), InDataS);

        if(SubNum == 1 && InDataS[1] == '1') break;

        if( !line.Pos("e+") && !line.Pos("e-") ) continue;
        else if(SubNum == 2)
        {
            if( !Check_Valid_Data (InDataS[2]) )
            {
                message = ": Invalid B(z) for magnetic lens " + IntToStr(i);

                throw Exception(message);
            }
            zb[++n] = InDataS[1].ToDouble()*1.e-3;
            b   [n] = InDataS[2].ToDouble();
        }
    }

    //  read lens excitation

    while (fgets(buff, 450, axb_file) != NULL)
    {
        line = buff;

        if(Trim(line).Length() == 0) continue;
        else
        {
            SubNum = Set_Substrings(line.UpperCase(), InDataS);
            ex = InDataS[1].ToDouble();
            break;
        }
    }

    fclose(axb_file);
}
//---------------------------------------------------------------------------
void MagLens::Set_Field_Range_Of_Mag_Lens(double* z1, double* z2)
{
    *z1 = zb[1]  * scalb + zlb;
    *z2 = zb[nb] * scalb + zlb;
}
//---------------------------------------------------------------------------
void MagLens::Set_B_To_Position(double z0[], double b0[])
{
    int i;
    double b0_unit;

    for(i=1; i <= nb; ++i)
    {
        z0[i] = zb[i]*scalb + zlb;

        //  convert the flux density to the value of unit excitation

        b0_unit =   b[i]/ ex;

        b0[i] = b0_unit*ex*amlb/scalb;
    }
}
//---------------------------------------------------------------------------
String MagLens::Get_FileName()
{
    return FileName.LowerCase();
}
//---------------------------------------------------------------------------
String MagLens::Get_Title()
{
    return Title;
}
//---------------------------------------------------------------------------
double MagLens::Get_zlb()
{
    return zlb;
}
//---------------------------------------------------------------------------
double MagLens::Get_amlb_ini()
{
    return amlb_ini;
}
//---------------------------------------------------------------------------
double MagLens::Get_amlb()
{
    return amlb;
}
//---------------------------------------------------------------------------
double MagLens::Get_scalb()
{
    return scalb;
}
//---------------------------------------------------------------------------
double MagLens::Get_mratio()
{
    return mratio;
}
//---------------------------------------------------------------------------
String MagLens::Get_mlink()
{
    return mlink;
}
//---------------------------------------------------------------------------
int MagLens::Get_ntlb()
{
    return ntlb;
}
//---------------------------------------------------------------------------
int MagLens::Get_nb()
{
    return nb;
}
//---------------------------------------------------------------------------
double MagLens::Get_ex()
{
    return ex;
}
//---------------------------------------------------------------------------
void MagLens::Set_FileName(String fname)
{
    FileName = fname;
}
//---------------------------------------------------------------------------
void MagLens::Set_zlb(double zp)
{
    zlb = zp;
}
//---------------------------------------------------------------------------
void MagLens::Set_amlb(double am)
{
    amlb = am;
}
//---------------------------------------------------------------------------
void MagLens::Set_scalb(double sb)
{
    scalb = sb;
}
//---------------------------------------------------------------------------
void MagLens::Set_ntlb(int ntb)
{
    ntlb = ntb;
}
//---------------------------------------------------------------------------
void MagLens::Set_mlink(String mlink_name)
{
    mlink = mlink_name;
}
//---------------------------------------------------------------------------
void MagLens::Set_mratio(double ma)
{
    mratio = ma;
}

