//---------------------------------------------------------------------------
#include "AberMain.h"
#include "AberIO.h"
#include "ChildWin.h"
#include "FieldFEM.h"
#include "FieldBIO.h"


//---------------------------------------------------------------------------
#pragma package(smart_init)
//---------------------------------------------------------------------------
void Compute_Pure_Coil_Defl_Field()
{
    int n, num_coil;

    InputData[AI]->AF   = new AxialFieldFunction[3];

    Read_BIO_data(&num_coil);

    Set_za();

    for(n=1; n <= num_coil; ++n) Evaluate_Each_Coil(n);

    Write_Out_Axial_Def_Field_Function(InputData[AI]->AF, 0, 0.0);
}
//---------------------------------------------------------------------------
void Read_BIO_data(int *num_coil)
{
    string line2, line_i, InDataS[251];
    int i, k, num_2, num_i, num_line;

    //  get the number of lines in the input file

    num_line = InputData[AI]->mesh.data_line_count;

    //  get z_range and number of intervals on axis

    line2 = InputData[AI]->mesh.data_line[1];
    num_2 = Set_Substrings(line2, InDataS);

    for(k=1; k <= num_2; ++k)
        if( !Check_Valid_Data (InDataS[k]) )
            throw Exception(": Invalid data on line 2 of input file");

    InputData[AI]->coor.z_range = atof(InDataS[1].c_str())*1.0e-3;
    InputData[AI]->coor.nj = atoi(InDataS[2].c_str());
    InputData[AI]->coor.symmetry = 1;

    if(num_2 == 3)
        InputData[AI]->coor.zc = (num_2 == 3) ? atof(InDataS[3].c_str())*1.0e-3 : 0.0;

    if(InputData[AI]->coor.z_range < 0.0)
        throw Exception(": The specified axial range for computation < 0");

    if(InputData[AI]->coor.nj < 0)
        throw Exception(": The specified number of intervals for computation < 0");


    //  get the number of specified coils

    *num_coil = 0;
    for(i=3; i < num_line; ++i)
    {
        line_i = InputData[AI]->mesh.data_line[i];
        num_i = Set_Substrings(line_i, InDataS);
        if(num_i == 6) ++(*num_coil);
    }

    //  get the parameters of each coil

    InputData[AI]->coil = new PureDeflCoil[*num_coil+1];

    for(i=1; i <= *num_coil; ++i)
    {
        line_i = InputData[AI]->mesh.data_line[i+2];
        Set_Substrings(line_i, InDataS);

        for(k=1; k <= 6; ++k)
            if( !Check_Valid_Data (InDataS[k]) )
                throw Exception(": Invalid data specified for Deflection Coil");

        InputData[AI]->coil[i].length = atof(InDataS[1].c_str())*1.0e-3;
        InputData[AI]->coil[i].r1     = atof(InDataS[2].c_str())*1.0e-3;
        InputData[AI]->coil[i].r2     = atof(InDataS[3].c_str())*1.0e-3;
        InputData[AI]->coil[i].phi    = atof(InDataS[4].c_str());
        InputData[AI]->coil[i].turn   = atof(InDataS[5].c_str());
        InputData[AI]->coil[i].type   = (atoi(InDataS[6].c_str()) == 1) ? "toroidal" : "saddle";
    }
}
//---------------------------------------------------------------------------
void Set_za()
{
    int j, jm;
    double h;

    jm = 2*InputData[AI]->coor.nj+1;

    InputData[AI]->coor.za = new double[jm+1];

    //  calculate interval length of step h and za[j]

    h = InputData[AI]->coor.z_range/(double)InputData[AI]->coor.nj;

    InputData[AI]->coor.za[1] = - InputData[AI]->coor.z_range;
    for(j = 2; j <= jm; ++j)  InputData[AI]->coor.za[j] = InputData[AI]->coor.za[j-1] + h;
}
//---------------------------------------------------------------------------
void Evaluate_Each_Coil(int n)
{
    double phi, sinp, sinp3, r11, r22, c1, c2, c3, c4, ca, cb, cc, cd;
    double h1, h2, al11, al12, al21, al22, s11, s12, s21, s22;
    double cs11, cs12, cs21, cs22, cos12, cos22, coss12, coss22;
    double f1, f2, f1a, f2a, f1b, f2b;
    double ct;
    int    j, jm1;

    //  set jm1 = number of axial points in the semi-range

    jm1 = InputData[AI]->coor.nj + 1;

    if(n == 1)
    {
        InputData[AI]->AF[1].fn = new double[jm1+1];
        InputData[AI]->AF[2].fn = new double[jm1+1];

        for(j=1; j <= jm1; ++j) InputData[AI]->AF[1].fn[j] = InputData[AI]->AF[2].fn[j] = 0.0;
    }

    //  set ct = 4.0e-7*InputData[AI]->coil[n].turn

    ct   = 4.e-7*InputData[AI]->coil[n].turn;


    phi   = InputData[AI]->coil[n].phi*atan(1.0)/45.;
    sinp  = sin(phi);
    sinp3 = sin(3.*phi);
    if (fabs(sinp ) < 1.e-10) sinp =0.0;
    if (fabs(sinp3) < 1.e-10) sinp3=0.0;

    r11 =  InputData[AI]->coil[n].r1*InputData[AI]->coil[n].r1;
    r22 =  InputData[AI]->coil[n].r2*InputData[AI]->coil[n].r2;
    c1  =  ct*sinp*(r22-r11)/(r22*r11);
    c2  =  ct*sinp3;
    c3  =  ct*sinp/InputData[AI]->coil[n].r2;
    c4  = -ct*sinp3/(24.*r22*InputData[AI]->coil[n].r2);
    ca  = 1./(8.*r11*r11);
    cb  = -1./(8.*r22*r22);
    cc  = (r11-r22)/(24.*r11*r11*r22*r22);
    cd  = r11+r22;

    //  loop for each specified z-coordinate

    for (j = 1; j <= jm1; ++j)
    {
        //  calculate various lengths

        h1   = -0.5*InputData[AI]->coil[n].length - InputData[AI]->coor.za[j];
        h2   =  0.5*InputData[AI]->coil[n].length - InputData[AI]->coor.za[j];
        al11 = sqrt(h1*h1+r11);
        al12 = sqrt(h1*h1+r22);
        al21 = sqrt(h2*h2+r11);
        al22 = sqrt(h2*h2+r22);

        //  calculate sines of angles

        s11  = InputData[AI]->coil[n].r1/al11;
        s12  = InputData[AI]->coil[n].r2/al12;
        s21  = InputData[AI]->coil[n].r1/al21;
        s22  = InputData[AI]->coil[n].r2/al22;

        //  calculate cosecants of angles

        cs11 = al11/InputData[AI]->coil[n].r1;
        cs12 = al12/InputData[AI]->coil[n].r2;
        cs21 = al21/InputData[AI]->coil[n].r1;
        cs22 = al22/InputData[AI]->coil[n].r2;

        //  calculate cosine of angles

        cos12  = h1/al12;
        cos22  = h2/al22;
        coss12 = cos12*cos12;
        coss22 = cos22*cos22;

        //  calculate first_harmonic field function for toroidal yoke

        f1 = h1 / (cs11+cs12);
        f2 = h2 / (cs21+cs22);
        InputData[AI]->AF[1].fn[j] += c1*(f2-f1);

        //  calculate third_harmonic field function for toroidal yoke

        f1a = ca*s11*(s11*s11+3.) + cb*s12*(s12*s12+3.0);
        f2a = ca*s21*(s21*s21+3.) + cb*s22*(s22*s22+3.0);
        f1b = cc * (cd+(cd+h1*h1)/(1.+cs11*cs12)) / (cs11+cs12);
        f2b = cc * (cd+(cd+h2*h2)/(1.+cs21*cs22)) / (cs21+cs22);
        f1  = h1*(f1a+f1b);
        f2  = h2*(f2a+f2b);
        InputData[AI]->AF[2].fn[j] += c2*(f2-f1);

        //  computation for saddle yoke (InputData[AI]->coil[n].type = saddle)

        if (InputData[AI]->coil[n].type == "saddle")
        {
            //  calculate the first harmonic field function due to saddle yoke

            f1 = (-coss12+2.)*cos12;
            f2 = (-coss22+2.)*cos22;
            InputData[AI]->AF[1].fn[j] += c3*(f2-f1);

            //  calculate the third harmonic field function due to saddle yoke

            f1 = (-20.+coss12*(25.-coss12*(18.-5.*coss12))) * cos12;
            f2 = (-20.+coss22*(25.-coss22*(18.-5.*coss22))) * cos22;
            InputData[AI]->AF[2].fn[j] += c4*(f2-f1);
        }
    }
}
//---------------------------------------------------------------------------
void Write_Out_Axial_Def_Field_Function
    (AxialFieldFunction AF[], int num_subele, double capp)
{
    string title;
    int   j, jm1, k;
    double zmm;

    title = InputData[AI]->mesh.data_line[0];
    fputs(title.c_str(), InputData[AI]->af_file);

    if(num_subele == 0)
    {
        fprintf(InputData[AI]->af_file, " \n\n\n");

        fprintf(InputData[AI]->af_file, "Axial magnetic deflection field functions by Biot-Savart Law\n\n");

        fprintf(InputData[AI]->af_file, "  z(millimetres)     D1(Teslas) D3(Teslas/m/m)\n\n");
        jm1 = InputData[AI]->coor.nj+1;
    }
    else
    {
        fprintf (InputData[AI]->af_file,
        "\nNumber of subelectrodes = %3d    Deflector capacitance = %10.4f pf",
            num_subele, capp);
        fprintf(InputData[AI]->af_file, "\n\n");

        fprintf(InputData[AI]->af_file, "Axial electrostatic deflection field functions by CDM\n\n");

        fprintf(InputData[AI]->af_file, "  z(millimetres)        F1(V/m)    F3(V/m/m/m)\n\n");
        jm1 = (InputData[AI]->coor.symmetry == 0) ? 2*InputData[AI]->coor.nj+1 : InputData[AI]->coor.nj+1;
    }

    for(j = 1; j <= jm1; ++j)
        fprintf(InputData[AI]->af_file, " %15.6lf%15.7e%15.7e\n",
            InputData[AI]->coor.zc+1000.*InputData[AI]->coor.za[j], AF[1].fn[j], AF[2].fn[j]);

    if(InputData[AI]->coor.symmetry == 1)
        for (j = 2; j <= jm1; ++j)
        {
            k   = jm1-j+1;
            zmm = -InputData[AI]->coor.za[k];
            fprintf(InputData[AI]->af_file, " %15.6lf%15.7e%15.7e\n",
                InputData[AI]->coor.zc+1000.*zmm, AF[1].fn[k], AF[2].fn[k]);
        }

    //  write end signal of distribution

   fprintf (InputData[AI]->af_file, "%77c\n\n\n 1111", '1');
}

