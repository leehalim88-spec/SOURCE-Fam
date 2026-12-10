//---------------------------------------------------------------------------
#include <vcl.h>
#include <stdio.h>
#include <math.h>
#pragma hdrstop
#pragma package(smart_init)

#include "AberMain.h"
#include "AberIO.h"
#include "ChildWin.h"
#include "Deflector.h"

//---------------------------------------------------------------------------

//  Constructor performs initialization

Deflector::Deflector():
    zdef  (0.0),
    rsdef (0.0),
    scadef(0.0),
    radef (0.0),
    nd(0)
{
    FileName = "";
    zd       = NULL;
    for(int i=0; i < 4; ++i) dh[i] = NULL;
}
//---------------------------------------------------------------------------
Deflector::~Deflector()
{
    delete[] zd;
    for(int i=0; i < 4; ++i) delete[] dh[i];
}
//---------------------------------------------------------------------------
void Deflector::Read_Deflector_Data(int i, String line)
{
    int    SubNum;
    String InDataS[251], message;

    // read data of deflectors

    SubNum = Set_Substrings(line, InDataS);

    FileName = InDataS[SubNum];
/*
    if( !Check_Valid_Data (InDataS[1])
     || !Check_Valid_Data (InDataS[2])
     || !Check_Valid_Data (InDataS[3])
     || !Check_Valid_Data (InDataS[4]) )
    {
        if(maindef != NULL && subdef == NULL && tertdef == NULL)
            throw Exception(": Invalid data for main deflector " + IntToStr(i));
        else if(maindef != NULL && subdef != NULL && tertdef == NULL)
            throw Exception(": Invalid data for sub deflector " + IntToStr(i));
        else if(maindef != NULL && subdef != NULL && tertdef != NULL)
            throw Exception(": Invalid data for tertiary deflector " + IntToStr(i));
    }
    else
    {
*/
        zdef   = InDataS[1].ToDouble()*1.e-3;
        rsdef  = InDataS[2].ToDouble();
        scadef = InDataS[3].ToDouble();
        radef  = InDataS[4].ToDouble();
//    }
}
//---------------------------------------------------------------------------
void Deflector::Read_Deflection_Functions(int i)
{
    int    n, j, SubNum;
    char   buff[451];
    FILE*  axd_file;
    String filename, message, line, InDataS[251], buff_str;

    // open axial deflection function file

//    if(DirName.Length() == 3)
//        filename = DirName + FileName.LowerCase();
//   else
//        filename = DirName + "\\" + FileName.LowerCase();

    filename = FileName.LowerCase();

    axd_file = fopen(filename.c_str(), "r");
    if(axd_file == NULL)
        throw Exception(": Can't open file: " + filename);

//    if(AI > 0)
//    {
//        InputData[AI]->ListBox1->Items->
//                Add("Opening Input File: " + filename);
//        InputData[AI]->ListBox1->Update();
//    }

    //  get Title of deflector

    fgets(buff, 450, axd_file);
    buff_str = buff;
    Title = Trim(buff_str);

    //  get the number of axial deflection function values on axis

    n = 0;
    while (fgets(buff, 450, axd_file) != NULL)
    {
        buff_str = buff;
        line = Trim(buff_str);

        SubNum = Set_Substrings(line, InDataS);

        if(SubNum == 1 && InDataS[1] == '1') break;

        if( !line.Pos("e+") && !line.Pos("e-") ) continue;
        else if(SubNum >= 2)                 ++n;
    }

    //  set nd = number of axial deflection function values on axis

    nd = n;


    //  allocate memory for zd[] and dh[]

    zd = new double[nd+1];
    for(j=0; j < 4; ++j) dh[j] = new double[nd+1];

    rewind(axd_file);


    //  read axial deflection functions

    n = 0;
    while (fgets(buff, 450, axd_file) != NULL)
    {
        buff_str = buff;
        line = Trim(buff_str);
        if( line.Length() == 0 ) continue;

        SubNum = Set_Substrings(line, InDataS);

        if(SubNum == 1 && InDataS[1] == '1') break;

        if( !line.Pos("e+") && !line.Pos("e-") ) continue;
        else if(SubNum >= 2)
        {
            zd[++n] = InDataS[1].ToDouble()*1.e-3;

            for(j=1; j <= SubNum-1; ++j)
            {
/*
                if( !Check_Valid_Data (InDataS[j+1]) )
                {
                    if(maindef != NULL && subdef == NULL && tertdef == NULL)
                        message = ": Invalid D1(z) or D3(z) for main deflector " + IntToStr(i);
                    else if(maindef != NULL && subdef != NULL && tertdef == NULL)
                        message = ": Invalid D1(z) or D3(z) for sub deflector " + IntToStr(i);
                    else if(maindef != NULL && subdef != NULL && tertdef != NULL)
                        message = ": Invalid D1(z) or D3(z) for tertiary deflector " + IntToStr(i);

                    throw Exception(message);
                }
*/
                dh[j][n] = InDataS[j+1].ToDouble();
            }
        }
    }
    fclose(axd_file);
}
//---------------------------------------------------------------------------
void Deflector::Set_Field_Range_Of_Deflector(double* z1, double* z2)
{
    *z1 = zd[1]  * scadef + zdef;
    *z2 = zd[nd] * scadef + zdef;
}
//---------------------------------------------------------------------------
void Deflector::Set_Deflection_Functions_To_Position
    (int k, double z0[], double d0[])
{
    int i, kh;
    double sfk;

    sfk = 1.0;
    kh = 2*k-1;
    for(i=1; i <= kh; ++i) sfk *= scadef;

    for(i=1; i <= nd; ++i)
    {
        z0[i] = zd[i]*scadef + zdef;
        d0[i] = dh[k][i]*rsdef/sfk;
    }
}
//---------------------------------------------------------------------------
String Deflector::Get_FileName()
{
    return FileName.LowerCase();
}
//---------------------------------------------------------------------------
String Deflector::Get_Title()
{
    return Title;
}
//---------------------------------------------------------------------------
double Deflector::Get_zdef()
{
    return zdef;
}
//---------------------------------------------------------------------------
double Deflector::Get_rsdef()
{
    return rsdef;
}
//---------------------------------------------------------------------------
double Deflector::Get_scadef()
{
    return scadef;
}
//---------------------------------------------------------------------------
double Deflector::Get_radef()
{
    return radef;
}
//---------------------------------------------------------------------------
int Deflector::Get_nd()
{
    return nd;
}
//---------------------------------------------------------------------------
void Deflector::Set_FileName(String fname)
{
    FileName = fname;
}
//---------------------------------------------------------------------------
void Deflector::Set_zdef(double zd)
{
    zdef = zd;
}
//---------------------------------------------------------------------------
void Deflector::Set_rsdef(double rs)
{
    rsdef = rs;
}
//---------------------------------------------------------------------------
void Deflector::Set_scadef(double sf)
{
    scadef = sf;
}

