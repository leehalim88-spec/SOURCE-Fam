//---------------------------------------------------------------------------
#include "AberMain.h"
#include "AberIO.h"
#include "ChildWin.h"
#include "FC_Process.h"
#include "FieldFEM.h"


int    ele_unit, num_unit;
double mlens_ex;

struct BHCurveData
{
    int nvalues;
    double *b, *h, *dhdb;
};

struct BoundaryPotentials
{
    double *vl, *vo, *vr;
};

BHCurveData*                BH;
BoundaryPotentials*         BP;

//---------------------------------------------------------------------------
#pragma package(smart_init)
//---------------------------------------------------------------------------
void Find_FEM_Mesh_Type(int n_rline)
{
    int     i, ijmax, ln1, n, num_line, num_i, num_i1, num_i2, n_zl, n_rl;
    string  line_i, line_i1, line_jz, line_jr, line_iz, line_ir, InDataS[251];

    num_line = InputData[AI]->mesh.data_line_count;

    //  set the ref number of line just after r-mesh table

    ln1 = 2*n_rline + 6;

    //  check if SOFEM mesh data file, if so reset ln1

    if(ln1 + 2*n_rline + 3 < num_line)
    {
        ++ln1;
        Get_Mesh_Ref_Lines(ln1, &n_zl, &n_rl, &line_jz, &line_iz);

        ln1 += (n_rl+2);
        Get_Mesh_Ref_Lines(ln1, &n_zl, &n_rl, &line_jr, &line_ir);

        if(line_jz != line_jr || line_iz != line_ir)
            ln1 = 2*n_rline + 6;
        else
            ln1 = 4*n_rline + 10;
    }

    InputData[AI]->mesh.section = 0;
    for(i=ln1; i < num_line; ++i)
    {
        line_i  = InputData[AI]->mesh.data_line[i];
        line_i1 = InputData[AI]->mesh.data_line[i+1];

        if(line_i.length() > 0 && isalpha(line_i.c_str()[0]) ) break;
        if(line_i.length() > 0 && line_i1.length() == 0) ++InputData[AI]->mesh.section;
    }

    InputData[AI]->mesh.ln_start = new int[InputData[AI]->mesh.section+1];
    InputData[AI]->mesh.ln_end   = new int[InputData[AI]->mesh.section+1];

    //  store the ref number of first and last lines in each data section

    n = 0;
    for(i=ln1; i < num_line; ++i)
    {
        line_i  = InputData[AI]->mesh.data_line[i];
        line_i1 = InputData[AI]->mesh.data_line[i+1];

        if( line_i.length() > 0 && isalpha(line_i.c_str()[0]) ) break;

        if(line_i.length() == 0 && line_i1.length() > 0)
            InputData[AI]->mesh.ln_start[++n] = i+1;
        if(line_i.length() > 0 && line_i1.length() == 0)
            InputData[AI]->mesh.ln_end[  n] = i;
    }


    //  find the mesh type based on the format of input data file

    InputData[AI]->mesh.inc = "";
    for(i=InputData[AI]->mesh.ln_start[1]; i <= InputData[AI]->mesh.ln_end[1]; ++i)
    {
        line_i  = InputData[AI]->mesh.data_line[i];
        line_i1 = InputData[AI]->mesh.data_line[i+1];

        if(line_i.length() == 0) continue;

        num_i = Set_Substrings(line_i, InDataS);
        num_i1= Set_Substrings(line_i1, InDataS);

        if(num_i == 4 && num_i1 == 3)   InputData[AI]->mesh.inc = "Def Electrode";
        else continue;
    }

    if(InputData[AI]->mesh.inc != "Def Electrode")
    {
        if(num_i == 4)                  InputData[AI]->mesh.inc = "Lens Electrode";
        else if(num_i == 5)
        {
            line_i  = InputData[AI]->mesh.data_line[InputData[AI]->mesh.ln_end[2]];

            num_i2  = Set_Substrings(line_i, InDataS);

            if(InputData[AI]->mesh.section == 1)       InputData[AI]->mesh.inc = "Lens Coil";
            if(InputData[AI]->mesh.section == 2)
            {
                if(num_i2 == 2)         InputData[AI]->mesh.inc = "Lens Polepiece";
                else if(num_i2 == 5)    InputData[AI]->mesh.inc = "Lens Circuit";
            }
            else if(InputData[AI]->mesh.section > 2)   InputData[AI]->mesh.inc = "Lens Saturation";
        }
        else if(num_i > 5)
        {
            for(i=1; i <= num_i; ++i)
                if((int)line_i.find(" 0") >=0 || (int)line_i.find("\t0") >= 0)    InputData[AI]->mesh.inc = "Lens Electrode";

            if(InputData[AI]->mesh.inc == "" && num_i == 7)
            {
                if(InputData[AI]->mesh.section == 1)       InputData[AI]->mesh.inc = "Def Coil";
                else if(InputData[AI]->mesh.section == 2)  InputData[AI]->mesh.inc = "Def Coil-Fe";
            }
        }
    }

    if(InputData[AI]->mesh.inc == "")
        throw Exception(": Optical elements are wrongly defined in mesh data file");

    //  initialize constants of component elements

    ijmax = InputData[AI]->mesh.i1*InputData[AI]->mesh.j1;

    InputData[AI]->mesh.epmu  = new double[ijmax+1];
    InputData[AI]->mesh.cj    = new double[ijmax+1];

    for (i=1; i <= ijmax; ++i)
    {
        InputData[AI]->mesh.epmu[i] = (InputData[AI]->mesh.inc == "Lens Saturation") ? 0.0 : 1.0;
        InputData[AI]->mesh.cj[i] = 0.0;
    }
}
//---------------------------------------------------------------------------
void Set_FEM_Mesh()
{
    int    ln1, n_zline, n_rline, ln2, n_zline2, n_rline2;
    string line_jz, line_iz, line_jr, line_ir, line2, InDataS[251];
    string line_jz2, line_ir2;
    double *zcoor, *rcoor;

//    Initialize_Mesh_Memory();
//    Initialize_FieldCOM_Memory ();

    //  get lines containg z and r mesh line ref numbers
    //  from z and r mesg tables

    ln1 = 3;
    Get_Mesh_Ref_Lines(ln1, &n_zline, &n_rline, &line_jz, &line_iz);

    ln1 += (n_rline+2);
    Get_Mesh_Ref_Lines(ln1, &n_zline, &n_rline, &line_jr, &line_ir);

    ln2 = ln1 + n_rline + 2;
    if(ln2 < InputData[AI]->mesh.data_line_count)
    {
     Get_Mesh_Ref_Lines(ln2, &n_zline2, &n_rline2, &line_jz2, &line_ir2);

     if(line_jz2 == line_jz && InputData[AI]->DataType == "FEM")
     {
        InputData[AI]->Close();
        throw Exception(": The input file you try to open is a second-order FEM mesh data file, which should be run with SOFEM package");
     }
    }


    //  if z-mesh or r-mesh line ref. numbers are different in z and r
    //  mesh tables, this input dat file is not valid mesh dat file

//    if(line_jz != line_jr || line_iz != line_ir)
//        throw Exception(": Invalid mesh data file");

    if(line_jz != line_jr)
    {
//        InputData[AI]->Error_Line = InputData[AI]->mesh.data_line[3].c_str();
//        Highlight_Error_Line(InputData[AI]->RichEdit1, 1);

//        InputData[AI]->Error_Line = InputData[AI]->mesh.data_line[5+n_rline].c_str();
//        Highlight_Error_Line(InputData[AI]->RichEdit1, 1);

        throw Exception(": Mesh ref. numbers in z direction are different in z and r table");
    }


    if(line_iz != line_ir)
        throw Exception(": Mesh ref. numbers in r direction are different in z and r table");

    // get mesh title, output option and mesh symmetry

    InputData[AI]->mesh.title = InputData[AI]->mesh.data_line[0];

    line2 = InputData[AI]->mesh.data_line[1];
    Set_Substrings(line2, InDataS);

    if( Check_Valid_Data (InDataS[1]) )
        InputData[AI]->mesh.pot_output = atoi(InDataS[1].c_str());
    else throw Exception(": Invalid data on line 2 of mesh input file");

    if( Check_Valid_Data (InDataS[2]) )
        InputData[AI]->mesh.symmetry = atoi(InDataS[2].c_str());
    else throw Exception(": Invalid data on line 2 of mesh input file");


    //  set the ref. number or principal mesh lines

    Set_Mesh_Line_Ref(n_zline, n_rline, line_jz, line_iz);

    //  read node coordinates

    zcoor = new double[InputData[AI]->mesh.j1*InputData[AI]->mesh.i1+1];
    rcoor = new double[InputData[AI]->mesh.j1*InputData[AI]->mesh.i1+1];

    ln1 = 3;
    Read_Node_Coordinates(ln1, n_zline, n_rline, zcoor);

    ln1 += (n_rline+2);
    Read_Node_Coordinates(ln1, n_zline, n_rline, rcoor);

    //  allocate memory for node data

    InputData[AI]->node = new NodeData[InputData[AI]->mesh.j1*InputData[AI]->mesh.i1+1];

    //  set fine node coordinates

    Set_Fine_Node_Coordinates(zcoor, n_zline, n_rline, "z coordinate");
    Set_Fine_Node_Coordinates(rcoor, n_zline, n_rline, "r coordinate");

    Find_FEM_Mesh_Type(n_rline);

    Read_Componenet_Data();


    Set_Number_of_Potentials();

    delete[] zcoor;
    delete[] rcoor;
}
//---------------------------------------------------------------------------
void Get_Mesh_Ref_Lines(int ln1, int *n_zline, int *n_rline,
    string *line_jz, string *line_iz)
{
    int    j, num_line;
    string line, InDataS[251];

    *line_jz = "";
    *line_iz = "";
    num_line = InputData[AI]->mesh.data_line_count;

    if(ln1 >= num_line)
        throw Exception(": Invalid mesh data file");

    //  get the ln-th line in the input dat file

    line   = InputData[AI]->mesh.data_line[ln1];

    //  get the number of z-mesh lines in the mesh table

    *n_zline = Set_Substrings(line, InDataS);

    //  store z mesh line ref. numbers from the mesh table

    for(j=1; j <= *n_zline; ++j) *line_jz += InDataS[j] + ' ';

    //  initialize the number of r-mesh lines

    *n_rline = 0;

    //  read mesh table from the (ln+1)th line

    for(j=ln1+1; j < num_line; ++j)
    {
        line = InputData[AI]->mesh.data_line[j];

        Set_Substrings(line, InDataS);

        if(line.length() == 0) break;

        //  store the r mesh line ref. numbers from the mesh table

        ++(*n_rline);
        *line_iz += InDataS[1] + ' ';
    }
}
//---------------------------------------------------------------------------
void Set_Mesh_Line_Ref
    (int n_zline, int n_rline, string line_jz, string line_iz)
{
    int    j;
    string InDataS[251];

    InputData[AI]->mesh.ja = new int[n_zline+1];
    InputData[AI]->mesh.ia = new int[n_rline+1];

    Set_Substrings(line_jz, InDataS);
    for(j=1; j <= n_zline; ++j)
        if( Check_Valid_Data (InDataS[j]) && (int)InDataS[j].find("-") < 0 && (int)InDataS[j].find(".") < 0)
            InputData[AI]->mesh.ja[j] = atoi(InDataS[j].c_str());
        else throw Exception(": Invalid z mesh line ref. number");

    Set_Substrings(line_iz, InDataS);
    for(j=1; j <= n_rline; ++j)
        if( Check_Valid_Data (InDataS[j]) && (int)InDataS[j].find("-") < 0 && (int)InDataS[j].find(".") < 0)
            InputData[AI]->mesh.ia[j] = atoi(InDataS[j].c_str());
        else throw Exception(": Invalid r mesh line ref. number");

    //  set the max. mesh line ref. numbers

    InputData[AI]->mesh.j1 = InputData[AI]->mesh.ja[n_zline];
    InputData[AI]->mesh.i1 = InputData[AI]->mesh.ia[n_rline];

    InputData[AI]->mesh.j2 = InputData[AI]->mesh.j1-1;
    InputData[AI]->mesh.i2 = InputData[AI]->mesh.i1-1;
}
//---------------------------------------------------------------------------
void Read_Node_Coordinates (int ln1, int n_zline, int n_rline, double coor[])
{
    int    i, j, nvalues;
    string line, InDataS[251];


    //  read z or r coordinates form mesh tables

    for(i=1; i <= n_rline; ++i)
    {
        line = InputData[AI]->mesh.data_line[i+ln1];

        nvalues = Set_Substrings(line, InDataS)-1;

        for(j=1; j <= nvalues; ++j)
            if( Check_Valid_Data (InDataS[j+1]) )
                coor[(j-1)*InputData[AI]->mesh.i1 + i] = atof(InDataS[j+1].c_str())*1.e-3;
            else
                throw Exception(": Invalid z or r coordinates");
    }
}
//---------------------------------------------------------------------------
void Set_Fine_Node_Coordinates
    (double coor[], int n_zline, int n_rline, string zr)
{
  double a, b, c, d, e, f, z1, z2, z3, z4, z5, z6;
  int    i, ia, ib, ir, j, ja, jb, k, k0, l;

  for (ir = 1; ir <= n_rline-1; ++ir)
  {
    ia = InputData[AI]->mesh.ia[ir];
    ib = InputData[AI]->mesh.ia[ir+1];
    f  = (double)(ib-ia);

    for (l = 2; l <= n_zline; ++l)
    {
      ja = InputData[AI]->mesh.ja[l-1];
      jb = InputData[AI]->mesh.ja[l];
      c  = (double)(jb-ja);
      z1 = coor[(l-2)*InputData[AI]->mesh.i1 + ir];
      z2 = coor[(l-1)*InputData[AI]->mesh.i1 + ir];
      z3 = coor[(l-2)*InputData[AI]->mesh.i1 + ir + 1];
      z4 = coor[(l-1)*InputData[AI]->mesh.i1 + ir + 1];

      for (j = ja; j <= jb; ++j)
      {
        k0 = (j-1) * InputData[AI]->mesh.i1;
        a  = (double)(jb-j);
        b  = (double)(j-ja);
        z5 = (a*z1+b*z2) / c;
        z6 = (a*z3+b*z4) / c;

        for (i = ia; i <= ib; ++i)
        {
          k = k0+i;
          d = (double)(ib-i);
          e = (double)(i-ia);
               if(zr == "z coordinate") InputData[AI]->node[k].z = (d*z5+e*z6) / f;
          else if(zr == "r coordinate") InputData[AI]->node[k].r = (d*z5+e*z6) / f;
        }
      }
    }
  }
}
//---------------------------------------------------------------------------
void Read_Componenet_Data()
{
    int    i, k, kr1, kr2, n, num_i;
    string line_i, InDataS[251];

    ele_unit = 0;
    if(InputData[AI]->mesh.inc == "Lens Electrode")
    {
        InputData[AI]->mesh.n_el = InputData[AI]->mesh.ln_end[1] - InputData[AI]->mesh.ln_start[1] + 1;
        InputData[AI]->lens_el   = new LensDeflElement[InputData[AI]->mesh.n_el + 1];

        n = 0;
        for(i=InputData[AI]->mesh.ln_start[1]; i <= InputData[AI]->mesh.ln_end[1]; ++i)
        {
            line_i  = InputData[AI]->mesh.data_line[i];

            num_i = Set_Substrings(line_i, InDataS);

            for(k=1; k <= num_i; ++k)
                if( !Check_Valid_Data (InDataS[k]) )
                    throw Exception(": Invalid electrode ref numbers");

            InputData[AI]->lens_el[++n].ja = atoi(InDataS[1].c_str());
            InputData[AI]->lens_el[  n].jb = atoi(InDataS[2].c_str());
            InputData[AI]->lens_el[  n].ia = atoi(InDataS[3].c_str());
            InputData[AI]->lens_el[  n].ib = atoi(InDataS[4].c_str());

            if(num_i > 4)
            {
                ele_unit = num_i-4;
                InputData[AI]->lens_el[n].vol = new double[ele_unit+1];

                for(k=1; k <= ele_unit; ++k)
                    InputData[AI]->lens_el[n].vol[k] = atof(InDataS[k+4].c_str());
            }
        }

        InputData[AI]->mesh.n_diel = 0;
        if(InputData[AI]->mesh.section == 3)
        {
            InputData[AI]->mesh.n_diel = InputData[AI]->mesh.ln_end[2] - InputData[AI]->mesh.ln_start[2] + 1;
            InputData[AI]->lens_diel   = new LensDeflElement[InputData[AI]->mesh.n_diel + 1];

            n = 0;
            for(i=InputData[AI]->mesh.ln_start[2]; i <= InputData[AI]->mesh.ln_end[2]; ++i)
            {
                line_i  = InputData[AI]->mesh.data_line[i];

                Set_Substrings(line_i, InDataS);

                for(k=1; k <= 5; ++k)
                    if( !Check_Valid_Data (InDataS[k]) )
                    throw Exception(": Invalid di-electrical material ref numbers");

                InputData[AI]->lens_diel[++n].ja = atoi(InDataS[1].c_str());
                InputData[AI]->lens_diel[  n].jb = atoi(InDataS[2].c_str());
                InputData[AI]->lens_diel[  n].ia = atoi(InDataS[3].c_str());
                InputData[AI]->lens_diel[  n].ib = atoi(InDataS[4].c_str());
                InputData[AI]->lens_diel[  n].par= atof(InDataS[5].c_str());
            }
        }
    }
    else if(InputData[AI]->mesh.inc == "Lens Coil")
    {
        InputData[AI]->mesh.n_coil = InputData[AI]->mesh.ln_end[1] - InputData[AI]->mesh.ln_start[1] + 1;
        InputData[AI]->lens_coil   = new LensDeflElement[InputData[AI]->mesh.n_coil + 1];

        n = 0;
        for(i=InputData[AI]->mesh.ln_start[1]; i <= InputData[AI]->mesh.ln_end[1]; ++i)
        {
            line_i  = InputData[AI]->mesh.data_line[i];

            Set_Substrings(line_i, InDataS);

            for(k=1; k <= 5; ++k)
                if( !Check_Valid_Data (InDataS[k]) )
                    throw Exception(": Invalid lens coil ref numbers");

            InputData[AI]->lens_coil[++n].ja = atoi(InDataS[1].c_str());
            InputData[AI]->lens_coil[  n].jb = atoi(InDataS[2].c_str());
            InputData[AI]->lens_coil[  n].ia = atoi(InDataS[3].c_str());
            InputData[AI]->lens_coil[  n].ib = atoi(InDataS[4].c_str());
            InputData[AI]->lens_coil[  n].par= atof(InDataS[5].c_str());
        }
    }
    else if(InputData[AI]->mesh.inc == "Lens Polepiece")
    {
        InputData[AI]->mesh.n_pl = InputData[AI]->mesh.ln_end[1] - InputData[AI]->mesh.ln_start[1] + 1;
        InputData[AI]->lens_pl   = new LensDeflElement[InputData[AI]->mesh.n_pl + 1];

        n = 0;
        for(i=InputData[AI]->mesh.ln_start[1]; i <= InputData[AI]->mesh.ln_end[1]; ++i)
        {
            line_i  = InputData[AI]->mesh.data_line[i];

            Set_Substrings(line_i, InDataS);

            for(k=1; k <= 5; ++k)
                if( !Check_Valid_Data (InDataS[k]) )
                    throw Exception(": Invalid lens polepiece ref numbers");

            InputData[AI]->lens_pl[++n].ja = atoi(InDataS[1].c_str());
            InputData[AI]->lens_pl[  n].jb = atoi(InDataS[2].c_str());
            InputData[AI]->lens_pl[  n].ia = atoi(InDataS[3].c_str());
            InputData[AI]->lens_pl[  n].ib = atoi(InDataS[4].c_str());
            InputData[AI]->lens_pl[  n].par= atof(InDataS[5].c_str());
        }
    }
    else if(InputData[AI]->mesh.inc == "Lens Circuit" || InputData[AI]->mesh.inc == "Lens Saturation")
    {
        InputData[AI]->mesh.n_pl = InputData[AI]->mesh.ln_end[1] - InputData[AI]->mesh.ln_start[1] + 1;
        InputData[AI]->lens_pl   = new LensDeflElement[InputData[AI]->mesh.n_pl + 1];

        n = 0;
        for(i=InputData[AI]->mesh.ln_start[1]; i <= InputData[AI]->mesh.ln_end[1]; ++i)
        {
            line_i  = InputData[AI]->mesh.data_line[i];

            Set_Substrings(line_i, InDataS);

            for(k=1; k <= 5; ++k)
                if( !Check_Valid_Data (InDataS[k]) )
                    throw Exception(": Invalid lens polepiece ref numbers");

            InputData[AI]->lens_pl[++n].ja = atoi(InDataS[1].c_str());
            InputData[AI]->lens_pl[  n].jb = atoi(InDataS[2].c_str());
            InputData[AI]->lens_pl[  n].ia = atoi(InDataS[3].c_str());
            InputData[AI]->lens_pl[  n].ib = atoi(InDataS[4].c_str());
            InputData[AI]->lens_pl[  n].par= atof(InDataS[5].c_str());
        }

        InputData[AI]->mesh.n_coil = InputData[AI]->mesh.ln_end[2] - InputData[AI]->mesh.ln_start[2] + 1;
        InputData[AI]->lens_coil   = new LensDeflElement[InputData[AI]->mesh.n_coil + 1];

        n = 0;
        for(i=InputData[AI]->mesh.ln_start[2]; i <= InputData[AI]->mesh.ln_end[2]; ++i)
        {
            line_i  = InputData[AI]->mesh.data_line[i];

            Set_Substrings(line_i, InDataS);

            for(k=1; k <= 5; ++k)
                if( !Check_Valid_Data (InDataS[k]) )
                    throw Exception(": Invalid lens coil ref numbers");

            InputData[AI]->lens_coil[++n].ja = atoi(InDataS[1].c_str());
            InputData[AI]->lens_coil[  n].jb = atoi(InDataS[2].c_str());
            InputData[AI]->lens_coil[  n].ia = atoi(InDataS[3].c_str());
            InputData[AI]->lens_coil[  n].ib = atoi(InDataS[4].c_str());
            InputData[AI]->lens_coil[  n].par= atof(InDataS[5].c_str());
        }
    }
    else if(InputData[AI]->mesh.inc == "Def Coil" || InputData[AI]->mesh.inc == "Def Coil-Fe")
    {
        InputData[AI]->mesh.n_coil = InputData[AI]->mesh.ln_end[1] - InputData[AI]->mesh.ln_start[1] + 1;
        InputData[AI]->defl_coil   = new LensDeflElement[InputData[AI]->mesh.n_coil + 1];

        n = 0;
        for(i=InputData[AI]->mesh.ln_start[1]; i <= InputData[AI]->mesh.ln_end[1]; ++i)
        {
            line_i  = InputData[AI]->mesh.data_line[i];

            Set_Substrings(line_i, InDataS);

            for(k=1; k <= 7; ++k)
                if( !Check_Valid_Data (InDataS[k]) )
                    throw Exception(": Invalid defl coil ref numbers");

            InputData[AI]->defl_coil[++n].ja = atoi(InDataS[1].c_str());
            InputData[AI]->defl_coil[  n].jb = atoi(InDataS[2].c_str());
            InputData[AI]->defl_coil[  n].ia = atoi(InDataS[3].c_str());
            InputData[AI]->defl_coil[  n].ib = atoi(InDataS[4].c_str());

            if(atoi(InDataS[5].c_str()) == 1)
                InputData[AI]->defl_coil[n].type = "toroidal";
            else if(atoi(InDataS[5].c_str()) == 2)
            {
                InputData[AI]->defl_coil[n].type = "saddle";
                kr1 = (InputData[AI]->defl_coil[n].ja-1)*InputData[AI]->mesh.i1 + InputData[AI]->defl_coil[n].ia;
                kr2 = (InputData[AI]->defl_coil[n].ja-1)*InputData[AI]->mesh.i1 + InputData[AI]->defl_coil[n].ib;
                InputData[AI]->defl_coil[n].dr = InputData[AI]->node[kr1].r - InputData[AI]->node[kr2].r;
            }
            else
                throw Exception(": Invalid defl coil type");

            InputData[AI]->defl_coil[  n].theta = atof(InDataS[6].c_str());
            InputData[AI]->defl_coil[  n].turns = atof(InDataS[7].c_str());
        }

        if(InputData[AI]->mesh.section == 2)
        {
            InputData[AI]->mesh.n_pl = InputData[AI]->mesh.ln_end[2] - InputData[AI]->mesh.ln_start[2] + 1;
            InputData[AI]->defl_fe   = new LensDeflElement[InputData[AI]->mesh.n_pl + 1];

            n = 0;
            for(i=InputData[AI]->mesh.ln_start[2]; i <= InputData[AI]->mesh.ln_end[2]; ++i)
            {
                line_i  = InputData[AI]->mesh.data_line[i];

                Set_Substrings(line_i, InDataS);

                for(k=1; k <= 5; ++k)
                    if( !Check_Valid_Data (InDataS[k]) )
                        throw Exception(": Invalid fe material ref numbers");

                InputData[AI]->defl_fe[++n].ja = atoi(InDataS[1].c_str());
                InputData[AI]->defl_fe[  n].jb = atoi(InDataS[2].c_str());
                InputData[AI]->defl_fe[  n].ia = atoi(InDataS[3].c_str());
                InputData[AI]->defl_fe[  n].ib = atoi(InDataS[4].c_str());
                InputData[AI]->defl_fe[  n].par= atoi(InDataS[5].c_str());
            }
        }
    }
    else if(InputData[AI]->mesh.inc == "Def Electrode")
    {
        InputData[AI]->mesh.n_el = 0;
        for(i=InputData[AI]->mesh.ln_start[1]; i <= InputData[AI]->mesh.ln_end[1]; ++i)
        {
            line_i  = InputData[AI]->mesh.data_line[i];

            if(Set_Substrings(line_i, InDataS) == 4) ++InputData[AI]->mesh.n_el;
        }

        InputData[AI]->defl_el   = new LensDeflElement[InputData[AI]->mesh.n_el + 1];

        n = 0;
        for(i=InputData[AI]->mesh.ln_start[1]; i <= InputData[AI]->mesh.ln_end[1]; ++i)
        {
            line_i  = InputData[AI]->mesh.data_line[i];

            int nvalues = Set_Substrings(line_i, InDataS);

            if(nvalues == 4)
            {
                for(k=1; k <= 4; ++k)
                    if( !Check_Valid_Data (InDataS[k]) )
                        throw Exception(": Invalid electrode ref numbers");

                InputData[AI]->defl_el[++n].ja = atoi(InDataS[1].c_str());
                InputData[AI]->defl_el[  n].jb = atoi(InDataS[2].c_str());
                InputData[AI]->defl_el[  n].ia = atoi(InDataS[3].c_str());
                InputData[AI]->defl_el[  n].ib = atoi(InDataS[4].c_str());

                InputData[AI]->defl_el[n].nt = 0;
            }
            else if(nvalues == 3)
            {
                ++(InputData[AI]->defl_el[n].nt);

                InputData[AI]->defl_el[n].theta1[InputData[AI]->defl_el[n].nt] = atof(InDataS[1].c_str());
                InputData[AI]->defl_el[n].theta2[InputData[AI]->defl_el[n].nt] = atof(InDataS[2].c_str());
                InputData[AI]->defl_el[n].vdef  [InputData[AI]->defl_el[n].nt] = atof(InDataS[3].c_str());
            }
        }
    }
}
//---------------------------------------------------------------------------
void Set_Number_of_Potentials()
{
    int    ln1;
    string line_i, InDataS[251];

    if(InputData[AI]->mesh.inc == "Lens Electrode")
    {
        ln1 = (InputData[AI]->mesh.section == 2) ? InputData[AI]->mesh.ln_start[2] :  InputData[AI]->mesh.ln_start[3];

        line_i  = InputData[AI]->mesh.data_line[ln1];

        num_unit = Set_Substrings(line_i, InDataS)-1;

        if(ele_unit > 0 && num_unit != ele_unit)
            throw Exception
            (": The numbers of unit potentials are different in boundary and electrode sections");

        InputData[AI]->mesh.n_pot = num_unit;
    }
    else if( (int)(InputData[AI]->mesh.inc).find("Def") < 0 )
        num_unit = 1;
    else if( (int)(InputData[AI]->mesh.inc).find("Def") >= 0 )
        num_unit = 2;
}
//---------------------------------------------------------------------------
void Compute_Lens_Electrode_Field()
{
    Mark_Components_Mesh_Elements(InputData[AI]->mesh.n_el, InputData[AI]->lens_el);

    Set_Components_Constants(InputData[AI]->mesh.n_diel, InputData[AI]->lens_diel, InputData[AI]->mesh.epmu);

    Read_Boundary_Potentials();

    Set_Axial_Coordinates_On_Axis();

    Compute_Potentials();

    Write_Out_Axial_Field_Function(InputData[AI]->AF);

}
//---------------------------------------------------------------------------
void Mark_Components_Mesh_Elements(int n_com, LensDeflElement comp[])
{
    int i, i0, j, ijmax, k, ka, kb, kc, kd, n;

    ijmax = InputData[AI]->mesh.i1*InputData[AI]->mesh.j1;
    InputData[AI]->mesh.iele  = new int[ijmax+1];
    InputData[AI]->mesh.ielea = new int[ijmax+1];

    for (i=1; i <= ijmax; ++i) InputData[AI]->mesh.iele[i] = InputData[AI]->mesh.ielea[i] = 0;

    if(InputData[AI]->mesh.inc != "Lens Electrode") return;

    //  reset InputData[AI]->mesh.iele[] to 1 in appropriate elements inside components

    for(n=1; n <= n_com; ++n)
    {
        kc = (comp[n].ja-1)*InputData[AI]->mesh.i2 + comp[n].ib - 1;
        kd = (comp[n].jb-2)*InputData[AI]->mesh.i2 + comp[n].ib - 1;

        for (kb = kc; kb <= kd; kb += InputData[AI]->mesh.i2)
        {
            ka = kb - comp[n].ib + comp[n].ia + 1;
            for (k = ka; k <= kb; ++k) InputData[AI]->mesh.iele[k] = 1;
        }

        //  reset InputData[AI]->mesh.ielea[] to n in appropriate elements inside components

        i0 = (comp[n].ia == 1) ? 2 : comp[n].ia;
        for (j = comp[n].ja; j <= comp[n].jb; ++j)
        for (i = i0; i <= comp[n].ib; ++i)
        {
            k = (j-1)*InputData[AI]->mesh.i2 + i - 1;
            InputData[AI]->mesh.ielea[k] = n;
        }
    }
}
//---------------------------------------------------------------------------
void Set_Components_Constants
    (int n_com, LensDeflElement comp[], double cc[])
{
    int k, ka, kb, kc, kd, n;

    for(n=1; n <= n_com; ++n)
    {
        kc = (comp[n].ja-1)*InputData[AI]->mesh.i2 + comp[n].ib - 1;
        kd = (comp[n].jb-2)*InputData[AI]->mesh.i2 + comp[n].ib - 1;
        for (kb = kc; kb <= kd; kb += InputData[AI]->mesh.i2)
        {
            ka = kb - comp[n].ib + comp[n].ia + 1;
            for (k = ka; k <= kb; ++k)  cc[k] = comp[n].par;
        }
    }
}
//---------------------------------------------------------------------------
void Read_Boundary_Potentials()
{
    int    i, ir, j, k, ln1, ln2, kmax;
    double *z1, *r1, *s1;

    //  get ref numbers of starting and ending lines of boundary
    //  potential section

    if(InputData[AI]->mesh.inc == "Lens Electrode")
    {
        ln1 = (InputData[AI]->mesh.section == 2) ? InputData[AI]->mesh.ln_start[2] :  InputData[AI]->mesh.ln_start[3];
        ln2 = (InputData[AI]->mesh.section == 2) ? InputData[AI]->mesh.ln_end[2]   :  InputData[AI]->mesh.ln_end[3];
    }
    else if(InputData[AI]->mesh.inc == "Lens Polepiece")
    {
        ln1 = InputData[AI]->mesh.ln_start[2];
        ln2 = InputData[AI]->mesh.ln_end[2];
    }

    //  allocate memory for BP

    BP = new BoundaryPotentials[num_unit+1];

    for(i=1; i <= num_unit; ++i)
    {
        BP[i].vl = new double[InputData[AI]->mesh.i1+1];
        BP[i].vo = new double[InputData[AI]->mesh.j1+1];
        BP[i].vr = new double[InputData[AI]->mesh.i1+1];
    }

    //  allocate memory for z1, r1, and s1

    kmax = (InputData[AI]->mesh.i1 > InputData[AI]->mesh.j1) ? InputData[AI]->mesh.i1 : InputData[AI]->mesh.j1;

    z1  = new double[kmax+1];
    r1  = new double[kmax+1];
    s1  = new double[kmax+1];

    //  copy r-coordinates of left-hand z-boundary into array z1 and r1

    for (i = 1; i <= InputData[AI]->mesh.i1; ++i)
    {
        z1[i] = InputData[AI]->node[i].z;
        r1[i] = InputData[AI]->node[i].r;
    }

    Set_Length_Along_Boundary (s1, z1, r1, InputData[AI]->mesh.i1);

    //  read potentials on left-hand z-boundary into array vl

    Read_vl_vo_vr (&ln1, ln2, InputData[AI]->mesh.i1, s1, "left");


    //  copy z-coordinates of outer r-boundary into arrays z1 and r1

    k = 1;
    for (j = 1; j <= InputData[AI]->mesh.j1; ++j)
    {
        z1[j] = InputData[AI]->node[k].z;
        r1[j] = InputData[AI]->node[k].r;
        k += InputData[AI]->mesh.i1;
    }

    Set_Length_Along_Boundary (s1, z1, r1, InputData[AI]->mesh.j1);

    //  read potentials on outer r-boundary into array vo

    Read_vl_vo_vr (&ln1, ln2, InputData[AI]->mesh.j1, s1, "outer");

    //  copy r-coordinates on right-hand z-boundary into array z1

    if(InputData[AI]->mesh.symmetry == 0 || InputData[AI]->mesh.inc == "Lens Polepiece")
    {
        ir = InputData[AI]->mesh.i1*(InputData[AI]->mesh.j1-1);
        for(i = 1; i <= InputData[AI]->mesh.i1; ++i)
        {
            j = i + ir;
            z1[i] = InputData[AI]->node[j].z;
            r1[i] = InputData[AI]->node[j].r;
        }

        Set_Length_Along_Boundary (s1, z1, r1, InputData[AI]->mesh.i1);

        //  read potentials on right-hand z-boundary into array vr

        Read_vl_vo_vr (&ln1, ln2, InputData[AI]->mesh.i1, s1, "right");
    }

    delete[] z1;
    delete[] r1;
    delete[] s1;
}
//---------------------------------------------------------------------------
void Set_Length_Along_Boundary
    (double s1[], double z1[], double r1[], int ip)
{
    int i;
    double dz, dr;

    s1[1] = 0.0;
    for (i = 2; i <= ip; ++i)
    {
        dz    = z1[i] - z1[i-1];
        dr    = r1[i] - r1[i-1];
        s1[i] = s1[i-1] + sqrt (dz * dz + dr * dr);
    }
}
//---------------------------------------------------------------------------
void Read_vl_vo_vr(int *ln1, int ln2, int i1, double z1[], string ID)
{
    string line_i, InDataS[251];
    double x, v_ip, *va, *vb;
    int    i, ia, ib, ip, n, nm1, nm;

    //  set first line in left, outer or right
    //  boundary potential sections

    line_i  = InputData[AI]->mesh.data_line[*ln1];

    //  get the number of unit potentials

    nm1 = Set_Substrings(line_i, InDataS)-1;

    //  if ib != 1, write error message

    if( Check_Valid_Data (InDataS[1]) )
        ib = atoi(InDataS[1].c_str());
    else
        throw Exception(": Invalid boundary data");

    if (ib != 1)
        throw Exception(": Wrong data specifying boundary potentials");

    va = new double[nm1+1];
    vb = new double[nm1+1];

    for(n = 1; n <= nm1; ++n)
      if( Check_Valid_Data (InDataS[n+1]) )
        vb[n] = atof(InDataS[n+1].c_str());
      else
        throw Exception(": Invalid boundary potential");

    //  do loop from second line of the section

    for(i= *ln1+1; i <= ln2; ++i)
    {
        // set ia = ib and va = vb

        ia = ib;
        for (n = 1; n <= nm1; ++n)  va[n] = vb[n];

        //  get next values of ib and vb

        line_i  = InputData[AI]->mesh.data_line[i];
        nm= Set_Substrings(line_i, InDataS)-1;

        if (nm != nm1)
            throw Exception(": Wrong data specifying boundary potentials");

        if( Check_Valid_Data (InDataS[1]) )
          ib = atoi(InDataS[1].c_str());
        else
          throw Exception(": Invalid boundary data");

        if(ib > i1)
            throw Exception(": Wrong data specifying boundary potentials");

        for (n = 1; n <= nm; ++n)
         if( Check_Valid_Data (InDataS[n+1]) )
           vb[n] = atof(InDataS[n+1].c_str());
         else
           throw Exception(": Invalid boundary potential");

        //  for all the mesh-pts between ia and ib, set the potential
        //  values by a linear interpolation between the values va and vb

        for (n = 1; n <= nm; ++n)
        {
            x = (vb[n]-va[n]) / (z1[ib]-z1[ia]);
            for (ip = ia; ip <= ib; ++ip)
            {
                v_ip = va[n]+(z1[ip]-z1[ia])*x;
                if(ID == "left")  BP[n].vl[ip] = v_ip;
                if(ID == "outer") BP[n].vo[ip] = v_ip;
                if(ID == "right") BP[n].vr[ip] = v_ip;
            }
        }

        //  if ib == i1, finish the current section

        if(ib == i1) break;
    }

    //  set the ref. number of first line of the next section

    *ln1 = i+1;
}
//---------------------------------------------------------------------------
void Set_Axial_Coordinates_On_Axis()
{
    int j, k;

    InputData[AI]->mesh.za = new double[InputData[AI]->mesh.j1+1];

    k = InputData[AI]->mesh.i1;
    for(j=1; j <= InputData[AI]->mesh.j1; ++j)
    {
        InputData[AI]->mesh.za[j] = InputData[AI]->node[k].z;
        k += InputData[AI]->mesh.i1;
    }
}
//---------------------------------------------------------------------------
void Compute_Potentials ()
{
    int ne, nmax;
    double *c, *sol;
    FEMCoefficients* coef;
    ICDCoefficients* icd;

    nmax = InputData[AI]->mesh.i1*InputData[AI]->mesh.j1;

    c    = new double[nmax+1];
    sol  = new double[nmax+1];
    coef = new FEMCoefficients[nmax+1];
    icd  = new ICDCoefficients[nmax+1];
    InputData[AI]->AF   = new AxialFieldFunction[num_unit+1];

    for(ne = 1; ne <= num_unit; ++ne)
    {
        InputData[AI]->ListBox1->Items->Add
        ("Computing potential distribution No. " + IntToStr(ne));
        InputData[AI]->ListBox1->Update();

        FCP_Form->ListBox1->Clear();
        FCP_Form->ListBox1->Items->Add
        ("Computing potential distribution No. " + IntToStr(ne));
        FCP_Form->ListBox1->Update();

        Compute_Unit_Potentials(ne, coef, icd, c, sol);

        if (InputData[AI]->mesh.pot_output)
            Write_Out_Potentials_at_Mesh_Nodes(ne, 0);
    }

    delete[] c;
    delete[] sol;
    delete[] coef;
    delete[] icd;
}
//---------------------------------------------------------------------------
void Compute_Unit_Potentials
    (int ne, FEMCoefficients coef[], ICDCoefficients icd[],
    double c[], double sol[])
{
    int nf, k;

    nf = (InputData[AI]->mesh.symmetry == 1 && InputData[AI]->mesh.inc == "Lens Electrode") ?
          InputData[AI]->mesh.i2*InputData[AI]->mesh.j2 : InputData[AI]->mesh.i2*(InputData[AI]->mesh.j1-2);

    if(ne == 1 && ele_unit == 0)
    {
        Generate_Coefficients_P(nf, coef);

        Compute_ICD_Coefficients(InputData[AI]->mesh.i2, nf, coef, icd);
    }

    if(ele_unit)  Generate_Coefficients_P(nf, coef);

    Set_Right_Hand_Side_C(nf, ne, c);

    if(ele_unit)
    {
        Reset_Coefficients_P_and_C(nf, ne, coef, c);

        Compute_ICD_Coefficients(InputData[AI]->mesh.i2, nf, coef, icd);
    }

    for (k = 1; k <= nf; ++k)  sol[k] = 0.0;

    Solve_FEM_Equations_by_ICCG(InputData[AI]->mesh.i2, nf, coef, icd, c, sol, ne);

    Get_Potential_V_From_sol(ne, sol);

    if(InputData[AI]->mesh.inc == "Lens Electrode") Get_Axial_Potentials(ne);
    if(InputData[AI]->mesh.inc == "Lens Polepiece") Get_Axial_Flux_Density();
}
//---------------------------------------------------------------------------
void Generate_Coefficients_P(int nf, FEMCoefficients coef[])
{
    int ir, j, k, l, la, lb, lc;
    double* f;

    f = new double[InputData[AI]->mesh.i1*10+1];

    //  set f coefficients for first column of quadrilaterals

    Set_Coefficients_F(f, InputData[AI]->mesh.i2, 1);

    //  do loops for each column of interior mesh-points

    for (j = 2; j <= InputData[AI]->mesh.j2; ++j)
    {
        //  set la, lb = range of equation numbers for off-axis mesh-points
        //  and lc     = equation number for axial mesh-point

        lc = (j-1)*InputData[AI]->mesh.i2;
        lb = lc - 1;
        la = lc - InputData[AI]->mesh.i2 + 1;

        //  set contributions from (j-1)-th column of quadrilaterals

        k = 0;
        for (l = la; l <= lb; ++l)
        {
            coef[l].p0 = f[k+8] + f[k+20];
            coef[l].p1 = f[k+19];
            k += 10;
        }
        coef[lc].p0 = f[k+8];
        coef[lc].p1 = 0.0;

        //  set f coefficients for j-th column of quadrilaterals

        Set_Coefficients_F(f, InputData[AI]->mesh.i2, j);

        //  loop for each column of interior mesh-points
        //  add contributions from j-th column of quadrilaterals

        k = 0;
        for (l = la; l <= lb; ++l)
        {
            coef[l].p0 += f[k+5] + f[k+11];
            coef[l].p1 += f[k+12];
            coef[l].p2  = f[k+7];
            coef[l].p3  = f[k+6] + f[k+14];
            coef[l].p4  = f[k+13];
            k += 10;
        }
        coef[lc].p0 += f[k+5];
        coef[lc].p2  = f[k+7];
        coef[lc].p3  = f[k+6];
        coef[lc].p4  = 0.0;
    }

    // for symmetrical case, compute contributions on right-hand boundary

    if(InputData[AI]->mesh.symmetry == 1 && InputData[AI]->mesh.inc == "Lens Electrode")
    {
        lb = nf - 1;
        la = nf - InputData[AI]->mesh.i2 + 1;
        k  = 0;
        for (l = la; l <= lb; ++l)
        {
            coef[l].p0 = f[k+8]  + f[k+20];
            coef[l].p1 = f[k+19];
            coef[l].p2 = 0.0;
            coef[l].p3 = 0.0;
            coef[l].p4 = 0.0;
            k += 10;
        }
        coef[nf].p0 = f[k+8];
        coef[nf].p1 = 0.0;
        coef[nf].p2 = 0.0;
        coef[nf].p3 = 0.0;
        coef[nf].p4 = 0.0;
    }

    //  reset p2 to zero for mesh-points adjacent to outer r-boundary

    ir = nf-InputData[AI]->mesh.i2+1;
    for (l = 1; l <= ir; l += InputData[AI]->mesh.i2) coef[l].p2 = 0.0;

    delete[] f;
}
//---------------------------------------------------------------------------
void Set_Coefficients_F(double f[], int i, int j)
{
    double za[7], ra[7], d[25];
    double z1, z2, z3, r1, r2, r3, b1, b2, b3, c1, c2, c3, det, r0, x, x1;
    int    lj, l, k, ka, kb, kp, m, n;

    //  initialize l and lj

    l  = 0;
    lj = (j-1)*InputData[AI]->mesh.i2 + 1;

    //  loop for i quadrilaterals in the j-th column of quadrilaterals

    ka = (j-1)*InputData[AI]->mesh.i1 + 1;
    kb = ka + i - 1;

    for (k = ka; k <= kb; ++k)
    {
        kp = k + InputData[AI]->mesh.i1;
        za[1] = InputData[AI]->node[k   ].z;
        za[2] = InputData[AI]->node[k+1 ].z;
        za[3] = InputData[AI]->node[kp+1].z;
        za[4] = InputData[AI]->node[kp  ].z;
        za[5] = za[1];
        za[6] = za[2];
        ra[1] = InputData[AI]->node[k   ].r;
        ra[2] = InputData[AI]->node[k+1 ].r;
        ra[3] = InputData[AI]->node[kp+1].r;
        ra[4] = InputData[AI]->node[kp  ].r;
        ra[5] = ra[1];
        ra[6] = ra[2];

        m = 0;
        for (n = 1; n<=4; ++n)
        {
            //  set z and r coordinates of vertices of triangular element

            z1 = za[n];
            z2 = za[n+1];
            z3 = za[n+2];
            r1 = ra[n];
            r2 = ra[n+1];
            r3 = ra[n+2];

            //  set finite element coefficients for triangular element

            //  det = 2 * (area of triangle)
            //  r0  = the distance between centre of triangle and axis z
            //  x   = r0/det
            //  x1  = eps*r0/det

            b1 = r2-r3;
            b2 = r3-r1;
            b3 = r1-r2;
            c1 = z3-z2;
            c2 = z1-z3;
            c3 = z2-z1;

            det  = b1*c2-b2*c1;
            r0   = (r1+r2+r3)/3.0;
            x    = r0/det;

            x1   = InputData[AI]->mesh.epmu[lj]*x;
            if (InputData[AI]->mesh.iele[lj] == 1 && ele_unit == 0) x1 *= 1.e10;

            c1 = c1;
            c2 = c2;
            c3 = c3;
            d[m+1] = (b1*b1+c1*c1)*x1;
            d[m+2] = (b1*b2+c1*c2)*x1;
            d[m+3] = (b1*b3+c1*c3)*x1;
            d[m+4] = (b2*b2+c2*c2)*x1;
            d[m+5] = (b2*b3+c2*c3)*x1;
            d[m+6] = (b3*b3+c3*c3)*x1;

            m += 6;
        }

        //  set finite element coefficients for quadrilateral area

        f[l+1] = d[ 1] + d[18] + d[22];
        f[l+2] = d[ 2] + d[23];
        f[l+3] = d[ 3] + d[15];
        f[l+4] = d[17] + d[20];
        f[l+5] = d[ 4] + d[ 7] + d[24];
        f[l+6] = d[ 5] + d[ 8];
        f[l+7] = d[ 9] + d[21];
        f[l+8] = d[ 6] + d[10] + d[13];
        f[l+9] = d[11] + d[14];
        f[l+10]= d[12] + d[16] + d[19];

        l += 10;
        ++lj;
    }
}
//---------------------------------------------------------------------------
void Set_Right_Hand_Side_C(int is, int m, double c[])
{
    int i, ir, j, k, n;
    double* f;

    f = new double[InputData[AI]->mesh.i1*10+1];

    ir = (InputData[AI]->mesh.j2-2)*InputData[AI]->mesh.i2 + 1;

    //  initialize all elements of c to zero

    for (i=1; i <= is; ++i)  c[i] = 0.0;

    //  set c for mesh-points adjacent to left-hand z-boundary

    Set_Coefficients_F(f, InputData[AI]->mesh.i2, 1);

    k = 0;
    for (i = 1; i < InputData[AI]->mesh.i2; ++i)
    {
        c[i] = -f[k+3]           * BP[m].vl[i]
               -(f[k+6]+f[k+14]) * BP[m].vl[i+1]
                -f[k+17]         * BP[m].vl[i+2];

        k  += 10;
    }

    //  set c for mesh-point adjacent to lower left-hand corner of mesh

    c[InputData[AI]->mesh.i2] = -f[k+3] * BP[m].vl[InputData[AI]->mesh.i2]
                 -f[k+6] * BP[m].vl[InputData[AI]->mesh.i1];

    //  reset c for mesh-point adjacent to upper left-hand corner of mesh

    c[1] += f[3] * BP[m].vl[1];

    //  set c for mesh-points adjacent to outer r-boundary

    j = 2;
    for (i=1; i <= ir; i += InputData[AI]->mesh.i2)
    {
        c[i] -= f[3] * BP[m].vo[j-1]
               +f[9] * BP[m].vo[j];

        Set_Coefficients_F(f, 1, j);

        c[i] -= f[2] * BP[m].vo[j]
               +f[7] * BP[m].vo[j+1];

        ++j;
    }

    //  for symmetric case, reset c for mesh-pt adjacent to upper right corner

    if(InputData[AI]->mesh.symmetry == 1 && InputData[AI]->mesh.inc == "Lens Electrode")
    {
        i = InputData[AI]->mesh.i2*(InputData[AI]->mesh.j2-1) + 1;
        c[i] -= f[3] * BP[m].vo[j-1]
               +f[9] * BP[m].vo[j];
    }

    //  for asymmetrical case, reset c for mesh-pts adjacent to right-hand z-boundary
    else
    {
        Set_Coefficients_F(f, InputData[AI]->mesh.i2, InputData[AI]->mesh.j2);

        k = 0;
        i = 2;
        for (n = ir; n <= is-1; ++n)
        {
            c[n] -= f[k+7]           * BP[m].vr[i-1]
                   +(f[k+6]+f[k+14]) * BP[m].vr[i]
                   +f[k+13]          * BP[m].vr[i+1];
            k += 10;
            ++i;
        }

        //  reset c for mesh-point adjacent to lower right-hand corner of mesh

        c[is] -= f[k+7] * BP[m].vr[InputData[AI]->mesh.i2]
                +f[k+6] * BP[m].vr[InputData[AI]->mesh.i1];

        //  reset c for mesh-point adjacent to upper right-hand corner of mesh

        c[ir] += f[7] * BP[m].vr[1];
    }

    delete[] f;
}
//---------------------------------------------------------------------------
void Reset_Coefficients_P_and_C
    (int nf, int ne, FEMCoefficients coef[], double c[])
{
    int   i, j, k, n, i2, j2, k1, k2;
    double ve;

    i2 = InputData[AI]->mesh.i2;
    j2 = nf/i2;

    // reset coefficients for mesh point from 1 to i2

    k = 0;
    n = i2;
    for (i = 1; i <= i2; ++i)
    {
        ++k;
        ++n;
        k2 = k + i2;
        if(InputData[AI]->mesh.ielea[n])
        {
            ve = InputData[AI]->lens_el[InputData[AI]->mesh.ielea[n]].vol[ne];
            c[k2] -= coef[k].p3*ve;

            if (i > 1)
            {
                c[k-1 ] -= coef[k-1].p1*ve;
                c[k2-1] -= coef[k  ].p2*ve;
            }
            if (i < i2)
            {
                c[k+1 ] -= coef[k].p1*ve;
                c[k2+1] -= coef[k].p4*ve;
            }
        }
    }

    // reset coefficients for mesh point from i2+1 to right side end

    for (j = 2; j <= j2; ++j)
    for (i = 1; i <= i2; ++i)
    {
        ++k;
        ++n;
        k1 = k - i2;
        k2 = k + i2;

        if(InputData[AI]->mesh.ielea[n])
        {
            ve = InputData[AI]->lens_el[InputData[AI]->mesh.ielea[n]].vol[ne];
            c[k1] -= coef[k1].p3*ve;

            if (i > 1)
            {
                c[k1-1] -= coef[k1-1].p4*ve;
                c[k-1 ] -= coef[k-1 ].p1*ve;
            }
            if (i < i2)
            {
                c[k1+1] -= coef[k1+1].p2*ve;
                c[k+1 ] -= coef[k   ].p1*ve;
            }

            if (j < j2 || InputData[AI]->mesh.symmetry == 0)
            {
                c[k2]  -= coef[k].p3*ve;
                if (i > 1)  c[k2-1] -= coef[k].p2*ve;
                if (i < i2) c[k2+1] -= coef[k].p4*ve;
            }
        }
    }

    // reset coefficients p for mesh points from 1 to i2

    k = 0;
    n = i2;
    for (i = 1; i <= i2; ++i)
    {
        ++k;
        ++n;
        if (InputData[AI]->mesh.ielea[n])
        {
            ve = InputData[AI]->lens_el[InputData[AI]->mesh.ielea[n]].vol[ne];
            c[k] = coef[k].p0*ve;
            coef[k].p3 = 0.0;
            if (i > 1)  coef[k-1].p1 = coef[k].p2 = 0.0;
            if (i < i2) coef[k  ].p1 = coef[k].p4 = 0.0;
        }
    }

    // reset coefficients p for mesh points from i2+1 to right side end

    for (j = 2; j <= j2; ++j)
    for (i = 1; i <= i2; ++i)
    {
        ++k;
        ++n;
        k1 = k - i2;
        if(InputData[AI]->mesh.ielea[n])
        {
            ve = InputData[AI]->lens_el[InputData[AI]->mesh.ielea[n]].vol[ne];
            c[k]   = coef[k].p0*ve;

            coef[k1].p3 = 0.0;
            if (i > 1)  coef[k1-1].p4 = coef[k-1].p1 = 0.0;
            if (i < i2) coef[k1+1].p2 = coef[k  ].p1 = 0.0;

            if (j < j2 || InputData[AI]->mesh.symmetry == 0)
            {
                coef[k].p3 = 0.0;
                if (i > 1)  coef[k].p2 = 0.0;
                if (i < i2) coef[k].p4 = 0.0;
            }
        }
    }
}
//---------------------------------------------------------------------------
void Compute_ICD_Coefficients
    (int i2, int is, FEMCoefficients coef[], ICDCoefficients icd[])
{
    double sum;
    int i, ik, j, k, m;
//    String message;

    // initialize m=0  (m counts the number of negative diagonal terms
    //                 in the approximate choleski decomposition)

    m = 0;

    //  initialize all choleski decomposition coefficients to zero

    for (k = 1; k <= is; ++k)
    {
        icd[k].d0 = 0.0;
        icd[k].d1 = 0.0;
        icd[k].d2 = 0.0;
        icd[k].d3 = 0.0;
        icd[k].d4 = 0.0;
    }

    //  line 1

    icd[1].d0 = coef[1].p0;
    if (icd[1].d0 < 0.0) ++m;
    icd[1].d1 = coef[1].p1/icd[1].d0;
    icd[1].d2 = coef[1].p2/icd[1].d0;
    icd[1].d3 = coef[1].p3/icd[1].d0;
    icd[1].d4 = coef[1].p4/icd[1].d0;

    //  lines 2 to i2

    for (i = 2; i <= i2; ++i)
    {
        icd[i].d0 = coef[i].p0 - icd[i-1].d0*icd[i-1].d1*icd[i-1].d1;
        if (icd[i].d0 < 0.0) ++m;
        icd[i].d1 =  coef[i].p1/icd[i].d0;
        icd[i].d4 =  coef[i].p4/icd[i].d0;
        icd[i].d3 = (coef[i].p3 - icd[i-1].d0*icd[i-1].d1*icd[i-1].d4)/icd[i].d0;
        icd[i].d2 = (coef[i].p2 - icd[i-1].d0*icd[i-1].d3*icd[i-1].d1)/icd[i].d0;
    }

    //  line i2+1

    icd[i2+1].d0 = coef[i2+1].p0
                  -icd[i2].d0*icd[i2].d1*icd[i2].d1
                  -icd[1 ].d0*icd[1].d3*icd[1].d3
                  -icd[2 ].d0*icd[2].d2*icd[2].d2;

    if(icd[i2+1].d0 < 0.0) ++m;

    icd[i2+1].d1 = (coef[i2+1].p1
                   -icd[1].d0*icd[1].d3*icd[1].d4
                   -icd[2].d0*icd[2].d3*icd[2].d2)/icd[i2+1].d0;
    icd[i2+1].d4 =  coef[i2+1].p4/icd[i2+1].d0;
    icd[i2+1].d3 = (coef[i2+1].p3 - icd[i2].d0*icd[i2].d1*icd[i2].d4)/icd[i2+1].d0;
    icd[i2+1].d2 = (coef[i2+1].p2 - icd[i2].d0*icd[i2].d3*icd[i2].d1)/icd[i2+1].d0;

    //  lines i2+2 to is

    j = i2 + 2;
    for (i = j; i <= is; ++i)
    {
        ik = i-i2;
        sum = icd[i-1 ].d0*icd[i-1 ].d1*icd[i-1].d1
             +icd[ik+1].d0*icd[ik+1].d2*icd[ik+1].d2
             +icd[ik  ].d0*icd[ik  ].d3*icd[ik].d3
             +icd[ik-1].d0*icd[ik-1].d4*icd[ik-1].d4;
        icd[i].d0 = coef[i].p0 - sum;

        if(icd[i].d0 < 0.0) ++m;

        icd[i].d1 = (coef[i].p1
                   -icd[ik  ].d0*icd[ik  ].d3*icd[ik  ].d4
                   -icd[ik+1].d0*icd[ik+1].d3*icd[ik+1].d2)/icd[i].d0;
        icd[i].d2 = (coef[i].p2 - icd[i-1].d0*icd[i-1].d3*icd[i-1].d1)/icd[i].d0;
        icd[i].d3 = (coef[i].p3 - icd[i-1].d0*icd[i-1].d1*icd[i-1].d4)/icd[i].d0;
        icd[i].d4 =  coef[i].p4/icd[i].d0;
    }

    //  reset values of d0[i] to their reciprocal values 1./d0[i]

    for (i = 1; i <= is; ++i)  icd[i].d0 = 1.0/icd[i].d0;
                                  
    //  write warning message if m > 0

//    if (m > 0)
//    {
//        message = "Warning: " + IntToStr(m)
//                 +"negative diagonal terms in decomposition matrix"
//                 +" (ICCG method may be unreliable)";
//
//        Application->MessageBox(message.c_str(), "Optics", MB_OK);
//    }
}
//---------------------------------------------------------------------------

void Solve_FEM_Equations_by_ICCG
    (int i2, int is, FEMCoefficients coef[], ICDCoefficients icd[],
     double c[], double sol[], int ne)
{
    int   i, ijmax, nitmax, nit;
    double eps, epsmax, a, b, c1, c1new, c2, dx, dxmax, xmin, xmax, xnew;
    double *r, *s;

    ijmax = InputData[AI]->mesh.i1*InputData[AI]->mesh.j1;

    r = new double[ijmax+1];
    s = new double[ijmax+1];

    //  set nitmax = maximum permitted number of iterations
    //  and epsmax = maximum permitted fractional error in solution

    nitmax = 1000;
    epsmax = 1.e-9;

    //  compute r = initial residuals vector

    Multiply_FE_Matrix_by_a_Vector(i2, is, coef, sol, r);

    for (i = 1; i <= is; ++i) r[i] = c[i]-r[i];

    //  compute y = initial p-vector

    Solve_FEM_Equations(i2, is, icd, r, c);

    //  compute scalar product c1

    c1 = 0.0;
    for (i = 1; i <= is; ++i)  c1 += r[i]*c[i];

    //  initialize number of iterations to zero

    nit = 0;

    //  start next iteration

    InputData[AI]->ListBox1->Items->Add("");
    FCP_Form->ListBox1->Items->Add("");
    do
    {
        ++nit;

        //  compute s = matrix * p-vector

        Multiply_FE_Matrix_by_a_Vector(i2, is, coef, c, s);

        //  compute scalar product c2

        c2 = 0.0;
        for (i = 1; i <= is; ++i)  c2 += c[i]*s[i];

        if (c2 == 0.0)  return;

        a = c1/c2;

        //  compute x = new solution vector,
        //  r         = new residuals vector,
        //  xmin      = minimum element of x,
        //  xmax      = maximum element of x,
        //  dxmax     = largest absolute change in x

        xmin  = 0.0;
        xmax  = 0.0;
        dxmax = 0.0;
        for (i = 1; i <= is; ++i)
        {
            dx   = a * c[i];
            xnew = sol[i] + dx;

            if (xnew < xmin)  xmin = xnew;
            else if (xnew > xmax)  xmax = xnew;

            if (fabs(dx) > dxmax) dxmax = fabs(dx);
            sol[i] = xnew;
            r[i] = r[i] - a*s[i];
        }

        //  calculate eps = maximum fractional error in x

        eps = dxmax/(xmax-xmin);

        if((int)(InputData[AI]->mesh.inc.find("Def")) >= 0)
        {
          InputData[AI]->ListBox1->Items->Strings[InputData[AI]->ListBox1->Items->Count-1]
          = "Solving FE equation for harmonic- " + IntToStr(ne) + "   Cycle =  " + IntToStr(nit) + "   Error = " + String(eps);

          FCP_Form->ListBox1->Items->Strings[FCP_Form->ListBox1->Items->Count-1]
          = "Solving FE equation for harmonic- " + IntToStr(ne) + "   Cycle =  " + IntToStr(nit) + "   Error = " + String(eps);
        }
        else
        {
          InputData[AI]->ListBox1->Items->Strings[InputData[AI]->ListBox1->Items->Count-1]
          = "Solving FE equation - " + IntToStr(ne) + "   Cycle =  " + IntToStr(nit) + "   Error = " + String(eps);

          FCP_Form->ListBox1->Items->Strings[FCP_Form->ListBox1->Items->Count-1]
          = "Solving FE equation - " + IntToStr(ne) + "   Cycle =  " + IntToStr(nit) + "   Error = " + String(eps);
        }
        InputData[AI]->ListBox1->Update();
        FCP_Form->ListBox1->Update();

        if (nit > nitmax)
            throw Exception(": ICCG method failed to converge");

        //  compute s = (ldltrans)**-1 * r

        Solve_FEM_Equations(i2, is, icd, r, s);

        //  compute new value of scalar product c1

        c1new = 0.0;
        for (i = 1; i <= is; ++i) c1new += r[i]*s[i];

        b = c1new/c1;

        //  compute y = new p-vector

        for (i = 1; i <= is; ++i) c[i] = s[i] + b*c[i];

        //  set c1 = new value of scalar product c

        c1 = c1new;

    } while (eps > epsmax);
}
//---------------------------------------------------------------------------
void Multiply_FE_Matrix_by_a_Vector
    (int i2, int is, FEMCoefficients coef[], double y[], double s[])
{
    int i, ia, ib, j, k;

    s[1] = coef[1].p0*y[1]    + coef[1].p1*y[2]
          +coef[1].p3*y[i2+1] + coef[1].p4*y[i2+2];

    //  set s[2] to s[i2+1]

    ia = 2;
    ib = i2+1;
    for (i = ia; i <= ib; ++i)
    {
        k = i+i2;
        s[i] = coef[i-1].p1*y[i-1] + coef[i].p0*y[i] + coef[i].p1*y[i+1]
              +coef[i  ].p2*y[k-1] + coef[i].p3*y[k] + coef[i].p4*y[k+1];
    }
    s[ib] += coef[1].p3*y[1] + coef[2].p2*y[2];

    //  set s[i2+2] to s[is-i2-1]

    ia = i2+2;
    ib = is-i2-1;
    for (i = ia; i <= ib; ++i)
    {
        j = i-i2;
        k = i+i2;
        s[i] = coef[j-1].p4*y[j-1] + coef[j].p3*y[j] + coef[j+1].p2*y[j+1]
              +coef[i-1].p1*y[i-1] + coef[i].p0*y[i] + coef[i  ].p1*y[i+1]
              +coef[i  ].p2*y[k-1] + coef[i].p3*y[k] + coef[i  ].p4*y[k+1];
    }

    //  set s[is-i2] to s[is-1]

    ia = is-i2;
    ib = is-1;
    for (i = ia; i <= ib; ++i)
    {
        j = i-i2;
        s[i] = coef[j-1].p4*y[j-1] + coef[j].p3*y[j] + coef[j+1].p2*y[j+1]
              +coef[i-1].p1*y[i-1] + coef[i].p0*y[i] + coef[i  ].p1*y[i+1];
    }
    s[ia] += coef[ia].p2*y[is-1] + coef[ia].p3*y[is];

    j = is-i2;
    s[is] = coef[j-1 ].p4*y[j-1]  + coef[j ].p3*y[j]
           +coef[is-1].p1*y[is-1] + coef[is].p0*y[is];
}
//---------------------------------------------------------------------------
void Solve_FEM_Equations
    (int i2, int is, ICDCoefficients icd[], double p[], double v[])
{
    int i, j, k;

    v[1] = p[1];

    for (i=2; i <= i2; ++i) v[i] = p[i] - icd[i-1].d1*v[i-1];

    v[i2+1] = p[i2+1] - icd[i2].d1*v[i2]
                      - icd[2 ].d2*v[2]
                      - icd[1 ].d3*v[1];

    for (i=i2+2; i <= is; ++i)
    {
        j = i-i2;
        v[i] = p[i] - icd[i-1].d1*v[i-1] - icd[j+1].d2*v[j+1]
                    - icd[j  ].d3*v[j]   - icd[j-1].d4*v[j-1];
    }

    //  icd.diviicd.de by the icd.diagonal matrix

    for(i=1; i <= is; ++i) v[i] *= icd[i].d0;

    //  perform backwaricd.d substitution

    for (i=is-1; i >= is-i2+1; --i)  v[i] -= icd[i].d1*v[i+1];

    i = is-i2;
    v[i] -= icd[i].d1*v[i+1] + icd[i].d2*v[is-1] + icd[i].d3*v[is];

    for (i = is-i2-1; i >= 1; --i)
    {
        k = i+i2;
        v[i] -= icd[i].d1*v[i+1]+ icd[i].d2*v[k-1]
               +icd[i].d3*v[k]  + icd[i].d4*v[k+1];
    }
}
//---------------------------------------------------------------------------
void Get_Potential_V_From_sol(int m, double sol[])
{
    int i, j, k, ka, kb, kc, kd, n;

    kc = 2*InputData[AI]->mesh.i1;
    kd = (InputData[AI]->mesh.symmetry == 1 && InputData[AI]->mesh.inc == "Lens Electrode") ?
          InputData[AI]->mesh.j1*InputData[AI]->mesh.i1 : InputData[AI]->mesh.j2*InputData[AI]->mesh.i1;

    n  = 0;

    //  copy elements of sol into appropriate elements of v

    for(kb=kc; kb <= kd; kb += InputData[AI]->mesh.i1)
    {
        ka = kb - InputData[AI]->mesh.i1 + 2;
        for (k=ka; k <= kb; ++k)
        {
            ++n;
            InputData[AI]->node[k].pot = sol[n];
        }
    }

    //  copy elements of vl and vr into appropriate elements of v

    for (i=1; i <= InputData[AI]->mesh.i1; ++i)
    {
        InputData[AI]->node[i].pot = BP[m].vl[i];
        if(InputData[AI]->mesh.symmetry == 0 || InputData[AI]->mesh.inc == "Lens Polepiece")
        {
            k = i + kd;
            InputData[AI]->node[k].pot = BP[m].vr[i];
        }
    }

    //  copy elements of vo into appropriate elements of v

    k = 1;
    for (j = 2; j <= InputData[AI]->mesh.j1; ++j)
    {
        k += InputData[AI]->mesh.i1;
        InputData[AI]->node[k].pot = BP[m].vo[j];
    }
}
//---------------------------------------------------------------------------
void Get_Axial_Potentials(int m)
{
    int j, k;

    //  allocate memory for AF[m].fn[]

    InputData[AI]->AF[m].fn = new double[InputData[AI]->mesh.j1+1];

    //  do loop for each axial mesh point

    k = 0;
    for(j=1; j <= InputData[AI]->mesh.j1; ++j)
    {
        k += InputData[AI]->mesh.i1;

        //  copy axial potential into the array AF[m].fn[]

        InputData[AI]->AF[m].fn[j] = InputData[AI]->node[k].pot;
    }
}
//---------------------------------------------------------------------------
void Write_Out_Axial_Field_Function(AxialFieldFunction AF[])
{
    int   j, n;
    double zm;

    fputs(InputData[AI]->mesh.title.c_str(), InputData[AI]->af_file);
    fprintf(InputData[AI]->af_file, " \n\n\n");

    if(InputData[AI]->mesh.inc == "Lens Electrode")
    {
        fprintf(InputData[AI]->af_file, "Axial electrostatic potential distribution by FEM\n\n");

        fprintf(InputData[AI]->af_file, "  z(millimetres)");
        for(n=1; n <= num_unit; ++n)
            fprintf (InputData[AI]->af_file, "      V%1d(Volts)",n);
    }
    else if( InputData[AI]->mesh.inc == "Lens Polepiece" || InputData[AI]->mesh.inc == "Lens Circuit"
          || InputData[AI]->mesh.inc == "Lens Coil" || InputData[AI]->mesh.inc == "Lens Saturation" )
    {
        fprintf(InputData[AI]->af_file, "Axial magnetic flux density distribution by FEM\n\n");
        fprintf(InputData[AI]->af_file, "  z(millimetres)      B(Teslas)");
    }
    else if( InputData[AI]->mesh.inc == "Def Coil" || InputData[AI]->mesh.inc == "Def Coil-Fe" )
    {
        fprintf(InputData[AI]->af_file, "Axial magnetic deflection field functions by FEM\n\n");

        fprintf(InputData[AI]->af_file, "  z(millimetres)");
        fprintf (InputData[AI]->af_file, "     D1(Teslas) D3(Teslas/m/m)");
    }
    else if( InputData[AI]->mesh.inc == "Def Electrode" )
    {
        fprintf(InputData[AI]->af_file, "Axial electrostatic deflection field functions by FEM\n\n");

        fprintf(InputData[AI]->af_file, "  z(millimetres)");
        fprintf (InputData[AI]->af_file, "        F1(V/m)    F3(V/m/m/m)");
    }

    fprintf (InputData[AI]->af_file, "\n\n");

    for(j=1; j <= InputData[AI]->mesh.j1; ++j)
    {
        fprintf(InputData[AI]->af_file, " %15.6f", InputData[AI]->mesh.za[j]*1.e3);

        for (n=1; n <= num_unit; ++n)
            fprintf(InputData[AI]->af_file, "%15.7e",AF[n].fn[j]);
        fprintf(InputData[AI]->af_file, "\n");
    }

    if(InputData[AI]->mesh.symmetry == 1)
    {
        zm = InputData[AI]->mesh.za[InputData[AI]->mesh.j1];
        for(j = InputData[AI]->mesh.j2; j >= 1; --j)
        {
            fprintf(InputData[AI]->af_file, " %15.6f",(2.0*zm-InputData[AI]->mesh.za[j])*1.e3);

            for(n=1; n <= num_unit; ++n)
                fprintf(InputData[AI]->af_file, "%15.7e",AF[n].fn[j]);
            fprintf(InputData[AI]->af_file, "\n");
        }
    }

    if( InputData[AI]->mesh.inc == "Lens Polepiece" || InputData[AI]->mesh.inc == "Lens Circuit"
     || InputData[AI]->mesh.inc == "Lens Coil" || InputData[AI]->mesh.inc == "Lens Saturation" )
    {
        fprintf(InputData[AI]->af_file, "%77c\n\n", '1');
        fprintf(InputData[AI]->af_file, " %10.2f Ampturns = Lens Excitation\n 1111\n", mlens_ex);
    }
    else
        fprintf(InputData[AI]->af_file, "%77c\n\n\n 1111\n", '1');
}
//---------------------------------------------------------------------------
void Compute_Elens_Overall_Axial_Potential(int EleNum, double vele[])
{
    String afname;
    int n, j;
    double zm, va;

    InputData[AI]->of_file = OpticsAber->Open_Output_Field_Files("oxv", &afname);

    fputs(InputData[AI]->mesh.title.c_str(), InputData[AI]->af_file);
    fprintf(InputData[AI]->of_file, " \n\n\n");


    fprintf(InputData[AI]->of_file, "Overall axial electrostatic potential distribution by FEM\n\n");

    fprintf(InputData[AI]->of_file, "  z(millimetres)      VA(Volts)");

    fprintf (InputData[AI]->of_file, "\n\n");

    for(j=1; j <= InputData[AI]->mesh.j1; ++j)
    {
        va = 0.0;
        for (n=1; n <= EleNum; ++n)
            va += InputData[AI]->AF[n].fn[j]*vele[n];

        fprintf(InputData[AI]->of_file, " %15.6f%15.7e\n", InputData[AI]->mesh.za[j]*1.e3, va);
    }

    if(InputData[AI]->mesh.symmetry == 1)
    {
        zm = InputData[AI]->mesh.za[InputData[AI]->mesh.j1];
        for(j = InputData[AI]->mesh.j2; j >= 1; --j)
        {
            va = 0.0;
            for (n=1; n <= EleNum; ++n)
                va += InputData[AI]->AF[n].fn[j]*vele[n];

            fprintf(InputData[AI]->of_file, " %15.6f%15.7e\n",(2.0*zm-InputData[AI]->mesh.za[j])*1.e3, va);
        }
    }

    fprintf(InputData[AI]->of_file, "%77c\n\n", '1');
    fprintf(InputData[AI]->of_file, "Electrose Voltages =");
    for (n=1; n <= EleNum; ++n)
        fprintf(InputData[AI]->of_file, "   %12.4f", vele[n]);

    fprintf(InputData[AI]->of_file, "\n\n 1111");

    fclose(InputData[AI]->of_file);
}
//---------------------------------------------------------------------------
void Write_Out_Potentials_at_Mesh_Nodes(int n, int mh)
{
    int   jm, i, j, ja, jb, jc;

    if(n == 1)
    {
        fputs   (InputData[AI]->mesh.title.c_str(), InputData[AI]->pot_file);
        fprintf (InputData[AI]->pot_file, " \n\n");
    }

    if(InputData[AI]->mesh.inc == "Lens Electrode")
        fprintf (InputData[AI]->pot_file, "Computed potentials at each mesh point of Unit Potential- %1d\n\n", n);
    if(InputData[AI]->mesh.inc == "Lens Polepiece" )
        fprintf (InputData[AI]->pot_file, "Computed potentials at each mesh point\n\n");
    else if(InputData[AI]->mesh.inc == "Lens Circuit" || InputData[AI]->mesh.inc == "Lens Coil"
         || InputData[AI]->mesh.inc == "Lens Saturation")
    {
        fprintf (InputData[AI]->pot_file, "Computed magnetic flux values at each mesh point\n");
        fprintf (InputData[AI]->pot_file, " %10.2f Ampturns = Lens Excitation\n", mlens_ex);
    }
    if(InputData[AI]->mesh.inc == "Def Coil" || InputData[AI]->mesh.inc == "Def Coil-Fe")
        fprintf (InputData[AI]->pot_file, "Computed potentials at each mesh point of Coil- %1d Harmonic- %1d\n\n", n, mh);
    if(InputData[AI]->mesh.inc == "Def Electrode")
        fprintf (InputData[AI]->pot_file, "Computed potentials at each mesh point of Harmonic- %1d\n\n", mh);

    //  set jm = the first integer equal to or greater than InputData[AI]->mesh.j1
    //           which is an exact multiple of 5

    jm = ((InputData[AI]->mesh.j1+4)/5) * 5;

    //  loop for writing out values of pot.v in groups of 5

    for (jc = 5; jc <= jm; jc += 5)
    {
        ja = jc - 4;
        jb = (jc > InputData[AI]->mesh.j1) ? InputData[AI]->mesh.j1 : jc;

        // write values from ja to jb

        fprintf (InputData[AI]->pot_file, "     ");
        for (j = ja; j <= jb; ++j)  fprintf (InputData[AI]->pot_file, "%15ld", j);
        fprintf (InputData[AI]->pot_file, "\n");

        //  loop for each mesh point in the radial direction i
        //  and write values of pot

        for (i = 1; i <= InputData[AI]->mesh.i1; ++i)
        {
            fprintf (InputData[AI]->pot_file, "%5ld",i);
            for (j = ja; j <=jb; ++j)
            fprintf (InputData[AI]->pot_file, "%15.7e", InputData[AI]->node[(j-1)*InputData[AI]->mesh.i1+i].pot);
            fprintf (InputData[AI]->pot_file, "\n");
        }
        fprintf (InputData[AI]->pot_file, "\n");
    }

    //  write an extra blank line in InputData[AI]->pot_file
    //  to indicate the end of the results

    fprintf (InputData[AI]->pot_file, "\n");
}
//---------------------------------------------------------------------------
void Compute_Lens_Polepiece_Field()
{
    Mark_Components_Mesh_Elements(InputData[AI]->mesh.n_pl, InputData[AI]->lens_pl);

    Set_Components_Constants(InputData[AI]->mesh.n_pl, InputData[AI]->lens_pl, InputData[AI]->mesh.epmu);

    Read_Boundary_Potentials();

    Set_Axial_Coordinates_On_Axis();

    Compute_Potentials();

    Write_Out_Axial_Field_Function(InputData[AI]->AF);
}
//---------------------------------------------------------------------------
void Compute_Lens_Circuit_Field()
{
    Set_Components_Constants(InputData[AI]->mesh.n_pl, InputData[AI]->lens_pl, InputData[AI]->mesh.epmu);

    Set_Components_Constants(InputData[AI]->mesh.n_coil, InputData[AI]->lens_coil, InputData[AI]->mesh.cj);

    Set_Axial_Coordinates_On_Axis();

    Compute_Vector_Potentials();

    Write_Out_Axial_Field_Function(InputData[AI]->AF);
}
//---------------------------------------------------------------------------
void Compute_Vector_Potentials()
{
    int i3, is, k, nmax;
    double *c, *sol;
    FEMCoefficients* coef;
    ICDCoefficients* icd;
    FGCoefficients   FG;

    i3 = InputData[AI]->mesh.i1 - 2;
    is = i3 * (InputData[AI]->mesh.j2-1);
    if (InputData[AI]->mesh.symmetry == 1) is += i3;

    nmax = InputData[AI]->mesh.i1*InputData[AI]->mesh.j1;

    c    = new double[nmax+1];
    sol  = new double[nmax+1];
    coef = new FEMCoefficients[nmax+1];
    icd  = new ICDCoefficients[nmax+1];
    InputData[AI]->AF   = new AxialFieldFunction[num_unit+1];

    FG.fa = new double[10*InputData[AI]->mesh.i1+1];
    FG.fb = new double[10*InputData[AI]->mesh.i1+1];
    FG.ga = new double[ 4*InputData[AI]->mesh.i1+1];
    FG.gb = new double[ 4*InputData[AI]->mesh.i1+1];


    //  set the coefficients of the finite element equations
    //  (p, p1, p2, p3, p4) and the right hand side (c)

    Generate_Coefficients_P(i3, is, FG, coef, c);

    Compute_ICD_Coefficients(i3, is, coef, icd);

    for (k = 1; k <= nmax; ++k)  sol[k] = 0.0;

    Solve_FEM_Equations_by_ICCG(i3, is, coef, icd, c, sol, 1);

    Get_Potential_V_From_sol(i3, is, sol);

    Compute_Axial_Flux_Density();

    if(InputData[AI]->mesh.pot_output > 1) Write_Out_Flux_Densities_in_Circuits();

    if(InputData[AI]->mesh.pot_output > 0)
    {
        Convert_Vector_Potentials_to_Fluxes();

        Write_Out_Potentials_at_Mesh_Nodes(1, 0);
    }

    delete[] c;
    delete[] sol;
    delete[] coef;
    delete[] icd;

    delete[] FG.fa;
    delete[] FG.fb;
    delete[] FG.ga;
    delete[] FG.gb;
}
//---------------------------------------------------------------------------
void Generate_Coefficients_P
     (int i3, int is, FGCoefficients FG, FEMCoefficients coef[], double c[])
{
    int kf, kg, kftot, kgtot, j, l, la, lb, ir;

    //  initialize lens excitation ani to zero  */

    mlens_ex = 0.0;

    //  set the parameters kftot and kgtot

    kftot = 10 * InputData[AI]->mesh.i2;
    kgtot = 4  * InputData[AI]->mesh.i2;

    //  set arrays fa and ga =
    //  f and g coefficients for first column of quadrilaterals

    Set_Coefficients_F(FG.fa, FG.ga, 1);

    //  do loop for each interior column of mesh

    for (j = 2; j <= InputData[AI]->mesh.j2; ++j)
    {
        //  set arrays fb and gb =
        //  f and g coefficients for j-th column of quadrilaterals

        Set_Coefficients_F(FG.fb, FG.gb, j);

        //  set finite element coefficients (p0, p1, p2, p3, p4)
        //  and right hand side (c) for the j-th column of mesh-points

        kf = kg = 0;
        lb = (j-1) * i3;
        la = lb - i3 + 1;
        for (l = la; l <= lb; ++l)
        {
            coef[l].p0 = FG.fa[kf+ 8] + FG.fa[kf+20]
                        +FG.fb[kf+ 5] + FG.fb[kf+11];
            coef[l].p1 = FG.fa[kf+19] + FG.fb[kf+12];
            coef[l].p2 = FG.fb[kf+ 7];
            coef[l].p3 = FG.fb[kf+ 6] + FG.fb[kf+14];
            coef[l].p4 = FG.fb[kf+13];

            c[l]  = FG.ga[kg+3] + FG.ga[kg+8]
                   +FG.gb[kg+2] + FG.gb[kg+5];

            kf += 10;
            kg += 4;
        }

        //  if j < InputData[AI]->mesh.j2, copy arrays fb and gb into arrays fa and ga

        if (j < InputData[AI]->mesh.j2)
        {
            for (kf = 1; kf <= kftot; ++kf)  FG.fa[kf] = FG.fb[kf];
            for (kg = 1; kg <= kgtot; ++kg)  FG.ga[kg] = FG.gb[kg];
        }
    }

    //  if nsym = 1, set finite element coefficients (p0, p1, p2, p3, p4)
    //  and right hand side (c) for mesh-points on the right hand
    //  boundary (= symmetry plane)

    if(InputData[AI]->mesh.symmetry == 1)
    {
        kf = kg = 0;
        lb = InputData[AI]->mesh.j2 * i3;
        la = lb - i3 + 1;
        for (l = la; l <= lb; ++l)
        {
            coef[l].p0 = FG.fb[kf+8] + FG.fb[kf+20];
            coef[l].p1 = FG.fb[kf+19];
            coef[l].p2 = 0.;
            coef[l].p3 = 0.;
            coef[l].p4 = 0.;

            c[l]  = FG.gb[kg+3] + FG.gb[kg+8];

            kf += 10;
            kg += 4;
        }
    }

    //  reset elements of p2 to zero
    //  for mesh-points adjacent to the outer boundary

    ir = is - i3 + 1;
    for (l = 1; l <= ir; l += i3)  coef[l].p2 = 0.0;

    //  reset elements of p1 and p4 to zero
    //  for mesh-points adjacent to the axis

    for (l = i3; l <= is; l += i3)  coef[l].p1 = coef[l].p4=0.0;
}
//---------------------------------------------------------------------------
void Set_Coefficients_F(double f[], double g[], int j)
{
    double za[7], ra[7], d[25], q[5],
           z1, z2, z3, r1, r2, r3, b1, b2, b3, c1, c2, c3,
           det, r0, x, pi, amu0;
    int    l, lg, lj, k, ka, kb, kp, m, n;

    //  set amu0 = magnetic permeability in vacuum

    pi   = 4.0 * atan(1.0);
    amu0 = 4.0 * pi * 1.e-7;

    //  set some integers

    l  = lg = 0;
    lj = (j-1)*InputData[AI]->mesh.i2 + 1;
    ka = (j-1)*InputData[AI]->mesh.i1 + 1;
    kb = j*InputData[AI]->mesh.i1 - 1;

    //  do loop for each quadrilateral in the j-th column

    for (k = ka; k <= kb; ++k)
    {
        //  set z and r coordinates of corner points of quadrilateral

        kp    = k + InputData[AI]->mesh.i1;
        za[1] = InputData[AI]->node[k   ].z;
        za[2] = InputData[AI]->node[k+1 ].z;
        za[3] = InputData[AI]->node[kp+1].z;
        za[4] = InputData[AI]->node[kp  ].z;
        za[5] = za[1];
        za[6] = za[2];
        ra[1] = InputData[AI]->node[k   ].r;
        ra[2] = InputData[AI]->node[k+1 ].r;
        ra[3] = InputData[AI]->node[kp+1].r;
        ra[4] = InputData[AI]->node[kp  ].r;
        ra[5] = ra[1];
        ra[6] = ra[2];

        //  do loop for each of four triangular elements

        m = 0;
        for (n = 1; n <= 4; ++n)
        {
            //  set z and r coordinates of vertices of triangular element

            z1 = za[n];
            z2 = za[n+1];
            z3 = za[n+2];
            r1 = ra[n];
            r2 = ra[n+1];
            r3 = ra[n+2];

            //  set finite element coefficients for triangular element

            b1 = r2 - r3;
            b2 = r3 - r1;
            b3 = r1 - r2;
            c1 = z3 - z2;
            c2 = z1 - z3;
            c3 = z2 - z1;

            det = b1*c2 - b2*c1;
            r0  = (r1+r2+r3) / 3.0;
            x   = det / (3.0*r0);
            c1 += x;
            c2 += x;
            c3 += x;
            x   = r0 / (2.*amu0*InputData[AI]->mesh.epmu[lj]*det);
            d[m+1] = (b1*b1+c1*c1)*x;
            d[m+2] = (b1*b2+c1*c2)*x;
            d[m+3] = (b1*b3+c1*c3)*x;
            d[m+4] = (b2*b2+c2*c2)*x;
            d[m+5] = (b2*b3+c2*c3)*x;
            d[m+6] = (b3*b3+c3*c3)*x;
            m += 6;

            q[n]   = (InputData[AI]->mesh.cj[lj]*1.e4) * r0 * det / 6.;

            //  increment value of lens excitation

            mlens_ex += 0.25*det*fabs(InputData[AI]->mesh.cj[lj]*1.e4);
        }

        //  set finite element coefficients for quadrilateral area

        f[l+1]  = d[1]  + d[18] + d[22];
        f[l+2]  = d[2]  + d[23];
        f[l+3]  = d[3]  + d[15];
        f[l+4]  = d[17] + d[20];
        f[l+5]  = d[4]  + d[7]  + d[24];
        f[l+6]  = d[5]  + d[8];
        f[l+7]  = d[9]  + d[21];
        f[l+8]  = d[6]  + d[10] + d[13];
        f[l+9]  = d[11] + d[14];
        f[l+10] = d[12] + d[16] + d[19];

        l += 10;

        g[lg+1] = q[3] + q[4] + q[1];
        g[lg+2] = q[4] + q[1] + q[2];
        g[lg+3] = q[1] + q[2] + q[3];
        g[lg+4] = q[2] + q[3] + q[4];

        lg += 4;
        ++lj;
    }
}
//---------------------------------------------------------------------------
void Get_Potential_V_From_sol(int i3, int is, double sol[])
{
    int i, it, ix, k, l, la, lb;

    it = InputData[AI]->mesh.i1 * InputData[AI]->mesh.j1;

    //  set values of pot on left-hand z-boundary to 0.0

    for (i=1; i <= InputData[AI]->mesh.i1; ++i) InputData[AI]->node[i].pot = 0.0;

    //  set values of pot on outer r-boundary and axis to 0.0
    //  and copy elements of sol into appropriate elements of pot

    k = InputData[AI]->mesh.i1;

    for (lb=i3; lb <= is; lb += i3)
    {
        la = lb-i3+1;
        InputData[AI]->node[++k].pot = 0.0;
        for (l=la; l <= lb; ++l) InputData[AI]->node[++k].pot = sol[l];

        //  set values of v on axis to 0.0

        InputData[AI]->node[++k].pot = 0.0;
    }

    //  for asymmetric case, set values of v on right-hand boundary to 0.0

    if(InputData[AI]->mesh.symmetry == 0)
    {
        ix = k+1;
        for (i = ix; i <= it; ++i) InputData[AI]->node[i].pot = 0.0;
    }
}
//---------------------------------------------------------------------------
void Compute_Axial_Flux_Density()
{
    double r1, r2, v1, v2;
    int    i, it, n;

    InputData[AI]->AF[1].fn = new double[InputData[AI]->mesh.j1+1];

    //  for each mesh-pt on the axis, calculate axial flux density
    //  at mesh-pt (in teslas)

    it = InputData[AI]->mesh.i1 * InputData[AI]->mesh.j1;
    n = 0;
    for (i = InputData[AI]->mesh.i1; i <= it; i += InputData[AI]->mesh.i1)
    {
        r1  = InputData[AI]->node[i-1].r;
        r2  = InputData[AI]->node[i-2].r;
        v1  = InputData[AI]->node[i-1].pot;
        v2  = InputData[AI]->node[i-2].pot;

        InputData[AI]->AF[1].fn[++n] = (v1*r2*r2*r2-v2*r1*r1*r1)
                      /(0.5*r1*r2*(r2*r2-r1*r1));
    }

    if(InputData[AI]->mesh.symmetry == 1) mlens_ex *= 2.0;
}
//---------------------------------------------------------------------------
void Write_Out_Flux_Densities_in_Circuits()
{
    double bbmax, z1, z2, z3, z4, zp, r1, r2, r3, r4, rp,
           v1, v2, v3, v4;
    double x1, x2, x3, x4, y1, y2, y3, y4;
    double p12, p13, p14, p23, p24, p34, p31, p41, p42;
    double q12, q13, q14, q23, q24, q34, q31, q41, q42;
    double a1, a2, a3, a4, b1, b2, b3, b4, c1, c2, c3, c4, det, a, b, c;
    double bz, br, bb;
    int    kmax, k, ka, kb, kc, kp, k1, k2, k3, lj;

    fputs   (InputData[AI]->mesh.title.c_str(), InputData[AI]->cct_file);
    fprintf (InputData[AI]->cct_file, "\n\nValues of flux density in magnetic circuits\n\n");
    fprintf (InputData[AI]->cct_file, "\n      z(mm)     r(mm)   B(Teslas)\n\n");

    //  initialize bbmax to 0. and kmax to 1
    //  (bbmax and kmax are used in locating the value and position
    //  of the peak flux density in the magnetic circuit)

    bbmax = 0.0;
    kmax  = 1;

    lj = 1;
    kc = InputData[AI]->mesh.i1*InputData[AI]->mesh.j2 - 1;

    //  do loops for every quadrilateral area of mesh

    for (kb = InputData[AI]->mesh.i2; kb <= kc; kb += InputData[AI]->mesh.i1)
    {
        ka = kb - InputData[AI]->mesh.i1+2;

        for (k = ka; k <= kb; ++k)
        {

            //  test whether the quadrilateral is in free space or in the
            //  magnetic circuit (amur(lj) = 1.0 signifies that the        */
            //  quadrilateral is in free space)                            */

            //  if the quadrilateral is in free space, continue

          if( InputData[AI]->mesh.epmu[lj] == 0.0 )
  //          if( InputData[AI]->mesh.epmu[lj] == 1.0
  //          || (InputData[AI]->mesh.inc == "Lens Saturation" && InputData[AI]->mesh.epmu[lj] == 0.0) )
            {
                ++lj;
                continue;
            }

            //  set z and r coordinates and vector potential values
            //  at corner points of quadrilateral

            kp = k + InputData[AI]->mesh.i1;
            z1 = InputData[AI]->node[k   ].z;
            z2 = InputData[AI]->node[k+1 ].z;
            z3 = InputData[AI]->node[kp+1].z;
            z4 = InputData[AI]->node[kp  ].z;
            r1 = InputData[AI]->node[k   ].r;
            r2 = InputData[AI]->node[k+1 ].r;
            r3 = InputData[AI]->node[kp+1].r;
            r4 = InputData[AI]->node[kp  ].r;
            v1 = InputData[AI]->node[k   ].pot;
            v2 = InputData[AI]->node[k+1 ].pot;
            v3 = InputData[AI]->node[kp+1].pot;
            v4 = InputData[AI]->node[kp  ].pot;

            //  calculate coordinates of centre point of quadrilateral

            zp = (z1+z2+z3+z4)*0.25;
            rp = (r1+r2+r3+r4)*0.25;

            //  calculate flux density components bz and br
            //  at centre point of quadrilateral

            x1 = z1 - zp;
            x2 = z2 - zp;
            x3 = z3 - zp;
            x4 = z4 - zp;
            y1 = r1 - rp;
            y2 = r2 - rp;
            y3 = r3 - rp;
            y4 = r4 - rp;

            p12 = (x1-x2)*y1*y2;
            p13 = (x1-x3)*y1*y3;
            p14 = (x1-x4)*y1*y4;
            p23 = (x2-x3)*y2*y3;
            p24 = (x2-x4)*y2*y4;
            p34 = (x3-x4)*y3*y4;
            p31 = -p13;
            p41 = -p14;
            p42 = -p24;
            q12 = (y1-y2)*x1*x2;
            q13 = (y1-y3)*x1*x3;
            q14 = (y1-y4)*x1*x4;
            q23 = (y2-y3)*x2*x3;
            q24 = (y2-y4)*x2*x4;
            q34 = (y3-y4)*x3*x4;
            q31 = -q13;
            q41 = -q14;
            q42 = -q24;

            a1 = -(p23*x4+p34*x2+p42*x3);
            a2 =  (p34*x1+p41*x3+p13*x4);
            a3 = -(p41*x2+p12*x4+p24*x1);
            a4 =  (p12*x3+p23*x1+p31*x2);
            b1 =  (p23+p34+p42);
            b2 = -(p34+p41+p13);
            b3 =  (p41+p12+p24);
            b4 = -(p12+p23+p31);
            c1 = -(q23+q34+q42);
            c2 =  (q34+q41+q13);
            c3 = -(q41+q12+q24);
            c4 =  (q12+q23+q31);

            det = a1+a2+a3+a4;
            a  = (a1*v1+a2*v2+a3*v3+a4*v4)/det;
            b  = (b1*v1+b2*v2+b3*v3+b4*v4)/det;
            c  = (c1*v1+c2*v2+c3*v3+c4*v4)/det;
            bz = a/rp + c;
            br = -b;

            //  calculate flux density bb at centre point of quadrilateral

            bb = sqrt(bz*bz+br*br);

            fprintf (InputData[AI]->cct_file, " %10.3f%10.3f%12.4f\n",
                     zp*1000.0, rp*1000.0, bb);

            //  if bb is greater than bbmax, reset values of bbmax and kmax
            //  to store the value and position of the greatest flux density
            //  found so far in the magnetic circuit

            if (bb-bbmax > 0.)
            {
                bbmax = bb;
                kmax  = k;
            }
            ++lj;
        }
    }

    //  calculate the coordinates zp and rp where the peak flux density
    //  in the magnetic circuit occurs

    k1 = kmax+1;
    k2 = kmax+InputData[AI]->mesh.i1+1;
    k3 = kmax+InputData[AI]->mesh.i1;
    zp = (InputData[AI]->node[kmax].z + InputData[AI]->node[k1].z + InputData[AI]->node[k2].z + InputData[AI]->node[k3].z)*0.25;
    rp = (InputData[AI]->node[kmax].r + InputData[AI]->node[k1].r + InputData[AI]->node[k2].r + InputData[AI]->node[k3].r)*0.25;

    fprintf(InputData[AI]->cct_file, "\n\nPosition and value of peak flux density\n");
    fprintf(InputData[AI]->cct_file, "\n      z(mm)     r(mm)   B(Teslas)\n\n");
    fprintf(InputData[AI]->cct_file, " %10.3f%10.3f%12.4f\n",
            zp*1000.0, rp*1000.0, bbmax);
}
//---------------------------------------------------------------------------
void Convert_Vector_Potentials_to_Fluxes()
{
    int    i, j, k, k0;
    double pi;

    pi = 4.0 * atan(1.0);

    // convert vector potentials to magnetic fluxes

    for(j=1; j <= InputData[AI]->mesh.j1; ++j)
    {
        k0 = (j-1)*InputData[AI]->mesh.i1;

        for(i=1; i <= InputData[AI]->mesh.i1; ++i)
        {
            k = k0 + i;
            InputData[AI]->node[k].pot = 2.0*pi*InputData[AI]->node[k].r*InputData[AI]->node[k].pot;
        }
    }
}
//---------------------------------------------------------------------------
void Get_Axial_Flux_Density()
{
    double *va, *va1, amu0, pi;
    int i, j;

    va      = new double[InputData[AI]->mesh.j1+1];
    va1     = new double[InputData[AI]->mesh.j1+1];
    InputData[AI]->AF[1].fn= new double[InputData[AI]->mesh.j1+1];

    i = 0;
    for (j = 1; j <= InputData[AI]->mesh.j1; ++j)
    {
        i += InputData[AI]->mesh.i1;
        va[j] = InputData[AI]->node[i].pot;
    }

    mlens_ex = (InputData[AI]->mesh.symmetry == 0) ?
               va[InputData[AI]->mesh.j1]-va[1] : 2.0*(va[InputData[AI]->mesh.j1]-va[1]);

    Get_Derivatives (InputData[AI]->mesh.za, va, va1, InputData[AI]->mesh.j1);

    //  mutiply ba by a factor of amu0 to obtain flux density distribution
    //  (in teslas), amu0 = magnetic permeability in vacuum                 */

    pi   = 4.0 * atan(1.0);
    amu0 = 4.0 * pi * 1.e-7;
    for (j=1; j <= InputData[AI]->mesh.j1; ++j)  InputData[AI]->AF[1].fn[j] = amu0*va1[j];

    delete[] va;
    delete[] va1;
}
//---------------------------------------------------------------------------
void Get_Derivatives(double x[], double y[], double y1[], int n)
{
    double *s, *a, *d;
    int i, n1;

    s  = new double[2*InputData[AI]->mesh.j1+1];
    a  = new double[2*InputData[AI]->mesh.j1+1];
    d  = new double[2*InputData[AI]->mesh.j1+1];

    //  calculate the cubic spline coefficients s(i),i = 1,n

    Compute_Cubic_Spline_Coefficients(x, y, s, n, a, d);

    //  calculate the first derivative y1(i), i = 1, n

    n1 = n-1;
    for(i=1; i <= n1; ++i)
        y1[i] = (y[i+1]-y[i])/d[i]-(s[i]+s[i]+s[i+1])*d[i]/6.0;

    y1[n] = (y[n]-y[n1])/d[n1]+s[n1]*d[n1]/6.0;

    delete[] s;
    delete[] a;
    delete[] d;
}
//---------------------------------------------------------------------------
void Compute_Cubic_Spline_Coefficients
    (double x[], double y[], double b[], int n, double a[] , double d[])
{
    double p;
    int i, i0;

    //  set coefficients d

    for(i=1; i < n; ++i)  d[i] = x[i+1] - x[i];

    //  set coefficients a and b of symmetric matrix equation

    for(i=2; i < n; ++i)
    {
        b[i] = 6.*((y[i+1]-y[i])/d[i]-(y[i]-y[i-1])/d[i-1]);
        a[i] = 2.*(d[i-1]+d[i]);
    }

    //  solve symmetric matrix equation a * s = b
    //  (the solution s overwrites b)

    //  step 1 - gaussian elimination

    for (i=3; i < n; ++i)
    {
        i0    = i-1;
        p     = d[i0]/a[i0];
        b[i] -= p*b[i0];
        a[i] -= p*d[i0];
    }

    //  step 2 - backward substitution

    b[n-1] /= a[n-1];
    for (i = n-2; i >= 2; --i)  b[i] = (b[i]-d[i]*b[i+1]) / a[i];

    //  insert the zero end curvature conditions b[1] = b[n] = 0.

    b[1] = b[n] = 0.0;
}
//---------------------------------------------------------------------------
void Compute_Saturation_Lens_Field()
{
    Read_BH_curves_data();

    Set_Components_Constants(InputData[AI]->mesh.n_pl, InputData[AI]->lens_pl, InputData[AI]->mesh.epmu);

    Set_Components_Constants(InputData[AI]->mesh.n_coil, InputData[AI]->lens_coil, InputData[AI]->mesh.cj);

    Set_Axial_Coordinates_On_Axis();

    Compute_Saturation_Vector_Potentials();

    Write_Out_Axial_Field_Function(InputData[AI]->AF);
}
//---------------------------------------------------------------------------
void Read_BH_curves_data()
{
    int n, num_curve, nsec, num_i, ln, ln1, ln2, i, k;
    string line_i, InDataS[251];

    //  set the number of BH curves specified

    num_curve = InputData[AI]->mesh.section - 2;

    BH = new BHCurveData[num_curve+1];

    //  do loop for each BH curve

    for(n=1; n <= num_curve; ++n)
    {
        //  get the line ref. numbers of BH curve n

        nsec=n+2;
        ln1 = InputData[AI]->mesh.ln_start[nsec];
        ln2 = InputData[AI]->mesh.ln_end[nsec];

        //  get the number of values of b & h of BH curve n

        BH[n].nvalues = ln2-ln1+1;

        BH[n].b    = new double[BH[n].nvalues+1];
        BH[n].h    = new double[BH[n].nvalues+1];
        BH[n].dhdb = new double[BH[n].nvalues+1];

        i = 0;
        for(ln=ln1; ln <= ln2; ++ln)
        {
            line_i  = InputData[AI]->mesh.data_line[ln];

            num_i = Set_Substrings(line_i, InDataS);

            if(num_i != 2)
                    throw Exception(": Wrongly defined BH curve "+ IntToStr(n));
            else
                for(k=1; k <= 2; ++k)
                    if( !Check_Valid_Data (InDataS[k]) )
                        throw Exception(": Invalid data in BH curve "+ IntToStr(n));

            BH[n].h[++i] = atof(InDataS[1].c_str());
            BH[n].b[  i] = atof(InDataS[2].c_str());
        }

        //  check that h[1] and b[1] are both greater than 0.0
        //  and set dhdb[1] = reciprocal of permeability for initial
        //  linear portion of magnetization curve

        if (BH[n].h[1] <= 0.0 || BH[n].b[1] <= 0.0)
            throw Exception(":  Invalid data in BH curve "+ IntToStr(n));

        BH[n].dhdb[1] = BH[n].h[1]/BH[n].b[1];

        //  if two or more points on the magnetization curve have been
        //  specified, check that the values of h and b are in
        //  monotonically increasing order, and set dhdb[i] = reciprocal
        //  of incremental permeability for each portion of BH curve

        if(BH[n].nvalues > 1)
            for (k = 2; k <= BH[n].nvalues; ++k)
            {
                if(BH[n].h[k] <= BH[n].h[k-1] || BH[n].b[k] <= BH[n].b[k-1])
                    throw Exception(":  BH curve " +
                    IntToStr(n)+ " data must be in monotonically increasing order");

                BH[n].dhdb[k] = (BH[n].h[k]-BH[n].h[k-1])
                               /(BH[n].b[k]-BH[n].b[k-1]);
            }
    }
}
//---------------------------------------------------------------------------
void Compute_Saturation_Vector_Potentials()
{
    int    i, i3, is, itest, k, nit, nmax;
    double cmax, dvmax, eps;
    double *c, *sol;
    char c_cmax[30], c_dvmax[30];
    FEMCoefficients* coef;
    ICDCoefficients* icd;
    FGCoefficients   FG;

    //  set parameters i3, is and eps

    i3 = InputData[AI]->mesh.i1 - 2;
    is = i3*(InputData[AI]->mesh.j2-1);
    if(InputData[AI]->mesh.symmetry == 1) is += i3;
    eps = 1.e-4;

    //  allocate memroy

    nmax = InputData[AI]->mesh.i1*InputData[AI]->mesh.j1;

    c    = new double[nmax+1];
    sol  = new double[nmax+1];
    coef = new FEMCoefficients[nmax+1];
    icd  = new ICDCoefficients[nmax+1];
    InputData[AI]->AF   = new AxialFieldFunction[num_unit+1];

    FG.fa = new double[10*nmax+1];
    FG.ga = new double[ 4*nmax+1];

    //  initialize vector potential v to 0

    for(i=1; i <= nmax; ++i) InputData[AI]->node[i].pot = 0.0;

    //  initialize number of completed iterations nit to 0

    nit = 0;

    while (1)
    {
        //  set the finite element coefficients f and g
        //  for every quadrilateral for the next newtons method iteration

        Set_Coefficients_F(FG.fa, FG.ga);

        //  set the right hand side (c) of the finite element equations

        Set_Right_Hand_Side_C(i3, FG.ga, c);

        //  calculate the absolute value of the largest absolute residual cmax

        Calculate_Max_Absolute_Residual(c, is, &cmax);

        //  set coefficients P of the finite element equations

        Generate_Coefficients_P(i3, FG.fa, coef);

        Compute_ICD_Coefficients(i3, is, coef, icd);

        for(k = 1; k <= nmax; ++k)  sol[k] = 0.0;

        Solve_FEM_Equations_by_ICCG(i3, is, coef, icd, c, sol, 1);

        //  add the computed changes sol in the mesh-pt potentials to the
        //  current potential values v to obtain an improved approximation
        //  to the true potential distribution, and test whether adequate
        //  convergence has been achieved
        //  itest = 0 signifies that adequate convergence has been achieved
        //  itest = 1 signifies that adequate convergence has not yet been
        //  achieved, and that another newtons method iteration is required

        Get_Potential_V_From_sol(eps, sol, i3, is, &itest);

        //  calculate absolute value of the largest potential change dvmax

        Calculate_Max_Absolute_Residual(sol, is, &dvmax);

        ++nit;
        sprintf(c_cmax,  "%15.7e", cmax);
        sprintf(c_dvmax, "%15.7e", dvmax);

        InputData[AI]->ListBox1->Items->Add
        ("iteration = "+ IntToStr(nit) + "  cmax = "+ c_cmax + "   dvmax = "+c_dvmax);
        InputData[AI]->ListBox1->Update();

        if(itest == 0) break;
    }

    //  write successful convergence message on terminal

    InputData[AI]->ListBox1->Items->Add("  Adequate convergence achieved");
    InputData[AI]->ListBox1->Update();

    Compute_Axial_Flux_Density();

    if(InputData[AI]->mesh.pot_output > 1) Write_Out_Flux_Densities_in_Circuits();

    if(InputData[AI]->mesh.pot_output > 0)
    {
        Convert_Vector_Potentials_to_Fluxes();

        Write_Out_Potentials_at_Mesh_Nodes(1, 0);
    }

    delete[] c;
    delete[] sol;
    delete[] coef;
    delete[] icd;

    delete[] FG.fa;
    delete[] FG.ga;
}
//---------------------------------------------------------------------------
void Set_Coefficients_F(double f[], double g[])
{
    double za[7], ra[7], va[7], d[25], q[13];
    double z1, z2, z3, r1, r2, r3, v1, v2, v3;
    double a1, a2, a3, b1, b2, b3, c1, c2, c3, det, r0, s0, br, bz, x, y;
    double pi, amu0, bb, s1, s2;
    int    l, lg, lj, k, ka, kb, kc, kp, m, mq, n, nmag;

    //  initialize s0 and mlens_ex

    pi = 4.0 * atan(1.0);
    amu0 = 4.0 * pi * 1.e-7;
    s0 = 1.0/amu0;
    mlens_ex = 0.0;

    //  initialize l, lg and lj

    l  = lg = 0;
    lj = 1;

    kc = InputData[AI]->mesh.i1*InputData[AI]->mesh.j2 - 1;

    //  loop for each quadrilateral area of mesh

    for(kb=InputData[AI]->mesh.i2; kb <= kc; kb += InputData[AI]->mesh.i1)
    {
        ka = kb - InputData[AI]->mesh.i1 + 2;

        for(k = ka; k <= kb; ++k)
        {
            kp    = k+InputData[AI]->mesh.i1;
            za[1] = InputData[AI]->node[k   ].z;
            za[2] = InputData[AI]->node[k +1].z;
            za[3] = InputData[AI]->node[kp+1].z;
            za[4] = InputData[AI]->node[kp  ].z;
            za[5] = za[1];
            za[6] = za[2];
            ra[1] = InputData[AI]->node[k   ].r;
            ra[2] = InputData[AI]->node[k +1].r;
            ra[3] = InputData[AI]->node[kp+1].r;
            ra[4] = InputData[AI]->node[kp  ].r;
            ra[5] = ra[1];
            ra[6] = ra[2];
            va[1] = InputData[AI]->node[k   ].pot;
            va[2] = InputData[AI]->node[k +1].pot;
            va[3] = InputData[AI]->node[kp+1].pot;
            va[4] = InputData[AI]->node[kp  ].pot;
            va[5] = va[1];
            va[6] = va[2];

            //  set nmag = magnetization curve identification number
            //  for quadrilateral currently under consideration

            nmag = (int)InputData[AI]->mesh.epmu[lj];

            //  do loop for each of four triangular elements

            m = mq = 0;
            for(n = 1; n <= 4; ++n)
            {
                //  set z and r coordinates of vertices of triangular element

                z1 = za[n];
                z2 = za[n+1];
                z3 = za[n+2];
                r1 = ra[n];
                r2 = ra[n+1];
                r3 = ra[n+2];
                v1 = va[n];
                v2 = va[n+1];
                v3 = va[n+2];

                //  set finite element coefficients for triangular element

                b1 = r2-r3;
                b2 = r3-r1;
                b3 = r1-r2;
                c1 = z3-z2;
                c2 = z1-z3;
                c3 = z2-z1;
                det = b1*c2-b2*c1;
                r0 =(r1+r2+r3)/3.0;
                x  = 1.0/(3.0*r0);
                b1 = -b1/det;
                b2 = -b2/det;
                b3 = -b3/det;
                c1 = c1/det + x;
                c2 = c2/det + x;
                c3 = c3/det + x;

                br = b1*v1+b2*v2+b3*v3;
                bz = c1*v1+c2*v2+c3*v3;
                a1 = b1*br+c1*bz;
                a2 = b2*br+c2*bz;
                a3 = b3*br+c3*bz;
                x  = r0*det;

                //  initialize y to 0 (the appropriate value for either an element
                //  in free space or an element whose flux density value lies on
                //  the initial linear portion of the magnetization curve)

                y = 0.0;

                //  case where the element is in free space
                //  set s1 = reciprocal of permeability of free space

                if(nmag == 0)  s1 = s0;
                else
                {
                    //  case where the element is in magnetic material
                    //  calculate the flux density value bb

                    bb = sqrt(br*br+bz*bz);

                    //  set the values of s1 and s2
                    //  s1=reciprocal of the permeability
                    //  s2=reciprocal of the incremental permeability

                    Set_s1_and_s2(nmag, bb, &s1, &s2);

                    //  if the flux density value does not lie on the
                    //  initial linear portion of the magnetization curve
                    //  (i.e. if s2.ne.s1), reset y to the appropriate
                    //  non-zero value)

                    if(s2 != s1)  y = (s2-s1)/(bb*bb);
                }

                d[m+1] = ((b1*b1+c1*c1)*s1+a1*a1*y) * x;
                d[m+2] = ((b1*b2+c1*c2)*s1+a1*a2*y) * x;
                d[m+3] = ((b1*b3+c1*c3)*s1+a1*a3*y) * x;
                d[m+4] = ((b2*b2+c2*c2)*s1+a2*a2*y) * x;
                d[m+5] = ((b2*b3+c2*c3)*s1+a2*a3*y) * x;
                d[m+6] = ((b3*b3+c3*c3)*s1+a3*a3*y) * x;
                m += 6;

                y = (InputData[AI]->mesh.cj[lj]*1.e4)/3.;
                q[mq+1] = (y-s1*a1) * x;
                q[mq+2] = (y-s1*a2) * x;
                q[mq+3] = (y-s1*a3) * x;
                mq += 3;

                //  increment value of mlens_ex

                mlens_ex += 0.25*det*fabs(InputData[AI]->mesh.cj[lj]*1.e4);
            }

            //  set finite element coefficients for quadrilateral area

            f[l+1]  = d[ 1] + d[18] + d[22];
            f[l+2]  = d[ 2] + d[23];
            f[l+3]  = d[ 3] + d[15];
            f[l+4]  = d[17] + d[20];
            f[l+5]  = d[ 4] + d[ 7] + d[24];
            f[l+6]  = d[ 5] + d[ 8];
            f[l+7]  = d[ 9] + d[21];
            f[l+8]  = d[ 6] + d[10] + d[13];
            f[l+9]  = d[11] + d[14];
            f[l+10] = d[12] + d[16] + d[19];
            l += 10;

            g[lg+1] = q[ 9] + q[11] + q[ 1];
            g[lg+2] = q[12] + q[ 2] + q[ 4];
            g[lg+3] = q[ 3] + q[ 5] + q[ 7];
            g[lg+4] = q[ 6] + q[ 8] + q[10];

            lg += 4;
            ++lj;
        }
    }
}
//---------------------------------------------------------------------------
void Set_s1_and_s2(int nmag, double bb, double* s1, double* s2)
{
    int i, nbh;
    double pi, amu0;

    pi = 4.0 * atan(1.0);
    amu0 = 4.0 * pi * 1.e-7;

    nbh = BH[nmag].nvalues;

    //  case: bb lies on initial linear portion of BH curve- namg

    if(bb <= BH[nmag].b[1])
    {
        *s1 = *s2 = BH[nmag].dhdb[1];
        return;
    }

    //  case: only a single point has been defined on BH curve- nmag
    //        or bb > Max. b on BH curve- nmag

    if(nbh == 1 || bb > BH[nmag].b[nbh])
    {
        *s2 = 1./amu0;
        *s1 = ( BH[nmag].h[nbh]+(bb-BH[nmag].b[nbh])*(*s2) ) / bb;
        return;
    }

    //  check if bb lies on central non-linear portion of BH curve- namg

    for (i=1; i <= nbh; ++i)
        if (bb <= BH[nmag].b[i])
        {
            *s1 = (BH[nmag].h[i]-(BH[nmag].b[i]-bb)*BH[nmag].dhdb[i]) / bb;
            *s2 = BH[nmag].dhdb[i];
            return;
        }
}
//---------------------------------------------------------------------------
void Set_Right_Hand_Side_C(int i3, double ga[], double c[])
{
    int ir, it, is, k, l, la, lb, m;

    ir = (InputData[AI]->mesh.i2-1)*(InputData[AI]->mesh.j2-1);
    it = 4*InputData[AI]->mesh.i2;

    //  set values of c for all mesh-pts interior to the boundaries

    k = 0;
    for(lb=i3; lb <= ir; lb += i3)
    {
        la = lb - i3 + 1;
        for(l=la; l <= lb; ++l)
        {
            m = k + it;
            c[l] = ga[k+3]+ga[k+8]+ga[m+2]+ga[m+5];
            k += 4;
        }
        k += 4;
    }

    if(InputData[AI]->mesh.symmetry == 1)
    {
        //  set values of c also for mesh-pts
        //  on the right-hand boundary (=symmetry plane)

        is = ir + i3;
        ++ir;
        for(l=ir; l <= is; ++l)
        {
            c[l] = ga[k+3] + ga[k+8];
            k += 4;
        }
    }
}
//---------------------------------------------------------------------------
void Calculate_Max_Absolute_Residual(double c[], int is, double *cmax)
{
    int i;

    *cmax = 0.0;
    for(i=1; i <= is; ++i)
        if(fabs(c[i]) > *cmax)  *cmax = fabs(c[i]);
}
//---------------------------------------------------------------------------
void Generate_Coefficients_P(int i3, double fa[], FEMCoefficients coef[])
{
    int ir, is, it, k, l, la, lb, m;

    ir = (InputData[AI]->mesh.i2-1)*(InputData[AI]->mesh.j2-1);
    is = ir;
    if (InputData[AI]->mesh.symmetry == 1) is = ir+i3;
    it = 10*InputData[AI]->mesh.i2;

    //  set coefficients p for all mesh-pts interior to the boundaries

    k = 0;
    for(lb=i3; lb <= ir; lb += i3)
    {
        la = lb-i3+1;
        for (l = la; l <= lb; ++l)
        {
            m = k+it;
            coef[l].p0 = fa[k+ 8] + fa[k+20] + fa[m+5] + fa[m+11];
            coef[l].p1 = fa[k+19] + fa[m+12];
            coef[l].p2 = fa[m+ 7];
            coef[l].p3 = fa[m+ 6] + fa[m+14];
            coef[l].p4 = fa[m+13];

            k += 10;
        }
        k += 10;
    }

    //  if InputData[AI]->mesh.symmetry = 1, set finite element coefficients P
    //  and right hand side (c) for mesh-points on the right hand
    //  boundary (= symmetry plane)

    if (InputData[AI]->mesh.symmetry == 1)
    {
        ++ir;
        for (l=ir; l <= is; ++l)
        {
            coef[l].p0 = fa[k+8] + fa[k+20];
            coef[l].p1 = fa[k+19];
            coef[l].p2 = 0.0;
            coef[l].p3 = 0.0;
            coef[l].p4 = 0.0;

            k += 10;
        }
    }

    //  reset elements of p2 to zero
    //  for mesh-points adjacent to the outer boundary

    ir = is - i3 + 1;
    for(l=1; l <= ir; l += i3)  coef[l].p2 = 0.0;

    //  reset elements of p1 and p4 to zero
    //  for mesh-points adjacent to the axis

    for(l = i3; l <= is; l += i3)  coef[l].p1 = coef[l].p4 = 0.0;
}
//---------------------------------------------------------------------------
void Get_Potential_V_From_sol(double eps, double sol[], int i3, int is, int* itest)
{
    double vmax, cmax;
    int    i, it, l, la, lb, k;

    it = InputData[AI]->mesh.i1*InputData[AI]->mesh.j1;

    //  add elements of sol[] to appropriate elements of InputData[AI]->node[].pot

    k = InputData[AI]->mesh.i1;
    for(lb=i3; lb <= is; lb += i3)
    {
        la=lb-i3+1;
        ++k;
        for(l=la; l <= lb; ++l)
        {
            ++k;
            InputData[AI]->node[k].pot += sol[l];
        }
        ++k;
    }

    //  calculate vmax = absolute value of Max. element of InputData[AI]->node[].pot

    vmax = 0.0;
    for (i=1; i <= it; ++i)
        if(fabs(InputData[AI]->node[i].pot) > vmax)  vmax = fabs(InputData[AI]->node[i].pot);

    //  set cmax = eps*vmax = largest permissible change in any element
    //  of sol[] for which the convergence may be considered adequate

    cmax = eps*vmax;

    //  test whether adequate convergence has been achieved

    *itest = 0;

    for (i=1; i <= is; ++i)
        if (fabs(sol[i]) > cmax)
        {
            *itest = 1;
            break;
        }
}
//---------------------------------------------------------------------------
void Compute_Mag_Defl_Field()
{
    Set_Components_Constants(InputData[AI]->mesh.n_pl, InputData[AI]->defl_fe, InputData[AI]->mesh.epmu);

    Set_Axial_Coordinates_On_Axis();

    Compute_Mag_Defl_Potentials();

    Write_Out_Axial_Field_Function(InputData[AI]->AF);
}
//---------------------------------------------------------------------------
void Compute_Mag_Defl_Potentials()
{
    int i3, j, k, mh, m0, m1, n, nf, nmax;
    double *gfm, *c, *sol;
    FEMCoefficients* coef;
    ICDCoefficients* icd;
    FourierCoefficients* FC;
    FGCoefficients   FG;

    nmax = InputData[AI]->mesh.i1*InputData[AI]->mesh.j1;

    gfm  = new double[InputData[AI]->mesh.i2*InputData[AI]->mesh.j2+1];
    c    = new double[nmax+1];
    sol  = new double[nmax+1];
    coef = new FEMCoefficients[nmax+1];
    icd  = new ICDCoefficients[nmax+1];
    FC   = new FourierCoefficients[num_unit+1];
    InputData[AI]->AF   = new AxialFieldFunction[num_unit+1];

    FG.fa = new double[10*nmax+1];
    FG.ga = new double[ 4*nmax+1];

    //  set parameters i3 and nf for normal case

    i3 = InputData[AI]->mesh.i2 - 1;
    nf = (InputData[AI]->mesh.symmetry == 1) ? InputData[AI]->mesh.j2 * i3 : (InputData[AI]->mesh.j2-1)*i3;

    //  compute first and third order harmonic Fourier coefficients

    Set_Mag_Fourier_Coefficients(FC);


    //  do loop for 1st and 3rd harmonics

    m0 = 0;
    for(mh=1; mh <= 3; mh += 2)
    {
        m1 = mh - m0;

        InputData[AI]->AF[m1].fn = new double[InputData[AI]->mesh.j1+1];

        for(j=1; j <= InputData[AI]->mesh.j1; ++j) InputData[AI]->AF[m1].fn[j] = 0.0;

        //  do loop for each coil defined in dat_file

        for (n=1; n <= InputData[AI]->mesh.n_coil; ++n)
        {
            if (FC[m1].am[n] == 0.0) continue;

            InputData[AI]->ListBox1->Items->Add
                ("Magnetic Deflection Coil - " + IntToStr(n));
            InputData[AI]->ListBox1->Update();

            FCP_Form->ListBox1->Clear();
            FCP_Form->ListBox1->Items->Add
            ("Magnetic Deflection Coil - " + IntToStr(n));
            FCP_Form->ListBox1->Update();

            //  set the coefficients g*fm for quadrilaterals in coils

            Set_Coefficients_gfm(n, m1, gfm, FC);

            //  set the coefficients (p0, ..., p4) and the right-hand
            //  side (c) of the finite element equations

            Generate_Coefficients_P(i3, nf, n, mh, gfm, FG, coef, c);

            //  incomplete_choleski_decomposition

            Compute_ICD_Coefficients(i3, nf, coef, icd);

            for (k = 1; k <= nmax; ++k)  sol[k] = 0.0;

            Solve_FEM_Equations_by_ICCG(i3, nf, coef, icd, c, sol, mh);

            //  copy the potentials into the array pot

            Get_Potential_V_From_sol(i3, nf, sol);

            //  calculate the deflection flux density distribution

            Get_Axial_Defl_Field_Functions(m1, mh);

            if(InputData[AI]->mesh.pot_output > 0)
                Write_Out_Potentials_at_Mesh_Nodes(n, mh);
        }

        ++m0;
    }

    delete[] gfm;
    delete[] c;
    delete[] sol;
    delete[] coef;
    delete[] icd;
    delete[] FC;

    delete[] FG.fa;
    delete[] FG.ga;
}
//---------------------------------------------------------------------------
void Set_Mag_Fourier_Coefficients(FourierCoefficients FC[])
{
    double pi, am0, thetar, cm, fm, sinfmt;
    int    m0, m1, mh, n;

    //  initialize pi and am0

    pi  = 4.0*atan(1.0);
    am0 = 4.0/pi;


    //  loop for each harmonic

    m0 = 0;
    for (mh=1; mh <= 3; mh += 2)
    {
        m1 = mh - m0;
        FC[m1].am = new double[InputData[AI]->mesh.n_coil+1];

        //  loop for each coil

        for (n=1; n <= InputData[AI]->mesh.n_coil; ++n)
        {
            fm = (double)mh;
            cm = (InputData[AI]->defl_coil[n].type == "saddle") ? fm : 1.0;

            thetar = InputData[AI]->defl_coil[n].theta*pi/180.;
            sinfmt = sin(fm*thetar);
            if (fabs(sinfmt) < 1.e-10) sinfmt = 0.0;

            FC[m1].am[n] = am0*InputData[AI]->defl_coil[n].turns*sinfmt / cm;
        }

        ++m0;
    }
}
//---------------------------------------------------------------------------
void Set_Coefficients_gfm
    (int n, int m1, double gfm[], FourierCoefficients FC[])
{
    double a0;
    int   i, k, ka, kb, kc, kd;

    //  initialise all elements of gfm to zero

    for (i = 1; i <= InputData[AI]->mesh.i2*InputData[AI]->mesh.j2; ++i) gfm[i] = 0.0;

    a0 = FC[m1].am[n];
    if (InputData[AI]->defl_coil[n].type == "saddle") a0 /= InputData[AI]->defl_coil[n].dr;

    //  set appropriate elements of gfm to the value a0

    kc = (InputData[AI]->defl_coil[n].ja-1)*InputData[AI]->mesh.i2 + InputData[AI]->defl_coil[n].ib - 1;
    kd = (InputData[AI]->defl_coil[n].jb-2)*InputData[AI]->mesh.i2 + InputData[AI]->defl_coil[n].ib - 1;

    for(kb=kc; kb <= kd; kb += InputData[AI]->mesh.i2)
    {
        ka = kb - InputData[AI]->defl_coil[n].ib + InputData[AI]->defl_coil[n].ia + 1;
        for (k=ka; k <= kb; ++k)  gfm[k] = a0;
    }
}
//---------------------------------------------------------------------------
void Generate_Coefficients_P
     (int i3, int nf, int n, int mh, double gfm[], FGCoefficients FG,
      FEMCoefficients coef[], double c[])
{
    int ir, j, l, la, lb, k, kg;

    //  initialize p0, p1, p2, p3, p4 and c

    for(j=1; j <= nf; ++j)
        coef[j].p0 =
        coef[j].p1 =
        coef[j].p2 =
        coef[j].p3 =
        coef[j].p4 = c[j] =0.;

    //  set coefficients f and g for first column of quadrilaterals

    Set_Coefficients_F(FG.fa, FG.ga, gfm, 1, n, mh);

    //  loop for each column of interior mesh-points

    for (j = 2; j <= InputData[AI]->mesh.j2; ++j)
    {
        lb = (j-1)*i3;
        la = lb - i3 + 1;

        //  set contributions from (j-1)-th column of quadrilaterals

        k = kg = 0;
        for(l = la; l <= lb; ++l)
        {
            coef[l].p0 = FG.fa[k + 8] + FG.fa[k +20];
            coef[l].p1 = FG.fa[k +19];
            c[l]       = FG.ga[kg+ 3] + FG.ga[kg+ 8];
            k  += 10;
            kg += 4;
        }

        //  set f and g coefficients for j-th column of quadrilaterals

        Set_Coefficients_F(FG.fa, FG.ga, gfm, j, n, mh);

        //  add contributions from j-th column of quadrilaterals

        k  = kg = 0;
        for (l = la; l <= lb; ++l)
        {
            coef[l].p0 += FG.fa[k + 5] + FG.fa[k +11];
            coef[l].p1 += FG.fa[k +12];
            coef[l].p2  = FG.fa[k + 7];
            coef[l].p3  = FG.fa[k + 6] + FG.fa[k +14];
            coef[l].p4  = FG.fa[k +13];
            c[l]       += FG.ga[kg+ 2] + FG.ga[kg+ 5];
            k  += 10;
            kg += 4;
        }
    }

    //  for symmetrical case, compute contributions from right-hand boundary

    if(InputData[AI]->mesh.symmetry == 1)
    {
        lb = InputData[AI]->mesh.j2 * i3;
        la = lb - i3 + 1;
        k  = 0;
        kg = 0;
        for (l = la; l <= lb; ++l)
        {
            coef[l].p0 = FG.fa[k+8]  + FG.fa[k+20];
            coef[l].p1 = FG.fa[k+19];
            coef[l].p2 = 0.0;
            coef[l].p3 = 0.0;
            coef[l].p4 = 0.0;
            c[l]       = FG.ga[kg+3] + FG.ga[kg+8];
            k += 10;
            kg += 4;
        }
    }

    //  reset p2 to zero for mesh-points adjacent to outer r-boundary

    ir = nf-i3+1;

    for (l = 1; l <= ir; l += i3) coef[l].p2 = 0.;

    //  reset p1 and p4 to zero for mesh-points adjacent to the axis

    for (l = i3; l <= nf; l += i3) coef[l].p1 = coef[l].p4 = 0.;
}
//---------------------------------------------------------------------------
void Set_Coefficients_F(double fa[], double ga[], double gfm[], int j, int nc, int mh)
{
    double za[7], ra[7], d[25], q[13];
    double fm, z1, z2, z3, r1, r2, r3, b1, b2, b3, c1, c2, c3;
    double det, r0, r1m, x, y, x1, y1, x2, y2;
    int   l, lg, lj, k, ka, kb, kp, m, n, n1;

    //  set some integers

    l  = 0;
    lg = 0;
    lj = (j-1)*InputData[AI]->mesh.i2 + 1;
    fm = (double)mh;

    //  do loop for the j-th column of quadrilaterals

    ka = (j-1)*InputData[AI]->mesh.i1 + 1;
    kb = ka + InputData[AI]->mesh.i1 - 2;
    for (k = ka; k <= kb; ++k)
    {
        //  set z and r**mh coordinates of corner points of quadrilateral

        kp   = k + InputData[AI]->mesh.i1;
        za[1] = InputData[AI]->node[k   ].z;
        za[2] = InputData[AI]->node[k +1].z;
        za[3] = InputData[AI]->node[kp+1].z;
        za[4] = InputData[AI]->node[kp  ].z;
        za[5] = za[1];
        za[6] = za[2];
        ra[1] = InputData[AI]->node[k   ].r;
        ra[2] = InputData[AI]->node[k +1].r;
        ra[3] = InputData[AI]->node[kp+1].r;
        ra[4] = InputData[AI]->node[kp  ].r;
        ra[5] = ra[1];
        ra[6] = ra[2];

        //  do loop for each of four triangular elements

        m = 0;
        for (n=1; n <= 4; ++n)
        {
            //  set z and r**mh coordinates of vertices of triangular element

            z1 = za[n];
            z2 = za[n+1];
            z3 = za[n+2];
            r1 = pow(ra[n],   (double)mh);
            r2 = pow(ra[n+1], (double)mh);
            r3 = pow(ra[n+2], (double)mh);

            //  set finite element coefficients for triangular element

            b1 = r2-r3;
            b2 = r3-r1;
            b3 = r1-r2;
            c1 = z3-z2;
            c2 = z1-z3;
            c3 = z2-z1;

            //  set det = 2 * area of triangle
            //      r0  = radius of centre of triangle
            //      r1m = r0**(1/mh)
            //      x   = r1m / det
            //      y   = (det * mh / (3*r0**1/m))**2
            //      x1  = amur * r0**(2/mh-1)/(2*det)
            //      y1  = amur * mh * det / (6*r0) (toroidal)
            //          =-amur * r0**(2/m-1) / 2   (saddle)
            //      x2  = mh*r0**(1-1/mh)

            det = b1*c2-b2*c1;
            r0  = (r1+r2+r3)/3.;
            r1m = pow(r0, 1.0/fm);
            x   = r1m/det;
            y   = fm*fm/(9*x*x);
            x1  = 0.5*InputData[AI]->mesh.epmu[lj]*x*r1m/r0;

            if(InputData[AI]->defl_coil[nc].type == "toroidal")
                y1 =  0.5*InputData[AI]->mesh.epmu[lj]*fm*det/(3.0*r0);
            else
                y1 = -0.5*InputData[AI]->mesh.epmu[lj]*r1m*r1m/r0;

            x2  = fm*r0/r1m;

            c1 = c1*x2;
            c2 = c2*x2;
            c3 = c3*x2;

            d[m+1] = (b1*b1+c1*c1+y)*x1;
            d[m+2] = (b1*b2+c1*c2+y)*x1;
            d[m+3] = (b1*b3+c1*c3+y)*x1;
            d[m+4] = (b2*b2+c2*c2+y)*x1;
            d[m+5] = (b2*b3+c2*c3+y)*x1;
            d[m+6] = (b3*b3+c3*c3+y)*x1;

            m += 6;

            y2 = y1*gfm[lj];

            n1 = (n-1)*3;
            if(InputData[AI]->defl_coil[nc].type == "toroidal") c1 = c2 = c3 = 1.;
            q[n1+1] = y2*c1;
            q[n1+2] = y2*c2;
            q[n1+3] = y2*c3;
        }

        //  set finite element coefficients for quadrilateral area

        fa[l+1]  = d[1]  + d[18] + d[22];
        fa[l+2]  = d[2]  + d[23];
        fa[l+3]  = d[3]  + d[15];
        fa[l+4]  = d[17] + d[20];
        fa[l+5]  = d[4]  + d[7]  + d[24];
        fa[l+6]  = d[5]  + d[8];
        fa[l+7]  = d[9]  + d[21];
        fa[l+8]  = d[6]  + d[10] + d[13];
        fa[l+9]  = d[11] + d[14];
        fa[l+10] = d[12] + d[16] + d[19];

        l += 10;

        ga[lg+1] = q[9]  + q[11] + q[1];
        ga[lg+2] = q[12] + q[2]  + q[4];
        ga[lg+3] = q[3]  + q[5]  + q[7];
        ga[lg+4] = q[6]  + q[8]  + q[10];

        lg += 4;
        ++lj;
    }
}
//---------------------------------------------------------------------------
void Get_Axial_Defl_Field_Functions(int m1, int mh)
{
    double r1, r2, r11, r22, v1, v2, x, pi, amu0;
    int   i, it, k;

    //  set amu0 = permeability in vacuum

    pi = 4.0 * atan (1.0);
    amu0 = (InputData[AI]->mesh.inc == "Def Electrode") ? -1.0 : 4.0*pi*1.0e-7;

    it = InputData[AI]->mesh.i1*InputData[AI]->mesh.j1;
    k  = 0;

    for (i = InputData[AI]->mesh.i1; i <= it; i += InputData[AI]->mesh.i1)
    {
        ++k;
        r1 = InputData[AI]->node[i-1].r;
        r2 = InputData[AI]->node[i-2].r;
        r11= r1*r1;
        r22= r2*r2;
        r1 = pow(r1, (double)mh);
        r2 = pow(r2, (double)mh);
        v1 = InputData[AI]->node[i-1].pot;
        v2 = InputData[AI]->node[i-2].pot;
        x  = amu0*(v1*r22*r2-v2*r11*r1)/(r1*r2*(r22-r11));
        InputData[AI]->AF[m1].fn[k] += x;
    }
}
//---------------------------------------------------------------------------
void Compute_Ele_Defl_Field()
{
    Set_Axial_Coordinates_On_Axis();

    Compute_Ele_Defl_Potentials();

    Write_Out_Axial_Field_Function(InputData[AI]->AF);
}
//---------------------------------------------------------------------------
void Compute_Ele_Defl_Potentials()
{
    int i3, j, k, mh, m0, m1, nf, nmax;
    double *c, *sol;
    FEMCoefficients* coef;
    ICDCoefficients* icd;
    FourierCoefficients* FC;
    FGCoefficients   FG;

    nmax = InputData[AI]->mesh.i1*InputData[AI]->mesh.j1;

    c    = new double[nmax+1];
    sol  = new double[nmax+1];
    coef = new FEMCoefficients[nmax+1];
    icd  = new ICDCoefficients[nmax+1];
    FC   = new FourierCoefficients[num_unit+1];
    InputData[AI]->AF   = new AxialFieldFunction[num_unit+1];

    FG.fa = new double[10*nmax+1];

    //  set parameters i3 and nf for normal case

    i3 = InputData[AI]->mesh.i2 - 1;
    nf = (InputData[AI]->mesh.symmetry == 1) ? InputData[AI]->mesh.j2 * i3 : (InputData[AI]->mesh.j2-1)*i3;

    //  compute first and third order harmonic Fourier coefficients

    Set_Ele_Fourier_Coefficients(FC);

    //  do loop for 1st and 3rd harmonics

    m0 = 0;
    for(mh=1; mh <= 3; mh += 2)
    {
        m1 = mh - m0;

        InputData[AI]->AF[m1].fn = new double[InputData[AI]->mesh.j1+1];

        for(j=1; j <= InputData[AI]->mesh.j1; ++j) InputData[AI]->AF[m1].fn[j] = 0.0;

        //  set the coefficients (p0, ..., p4) and the right-hand
        //  side (c) of the finite element equations

        Generate_Coefficients_P(mh, nf, FG, FC, coef, c);

        //  incomplete_choleski_decomposition

        Compute_ICD_Coefficients(i3, nf, coef, icd);

        for (k = 1; k <= nmax; ++k)  sol[k] = 0.0;

        FCP_Form->ListBox1->Clear();
        Solve_FEM_Equations_by_ICCG(i3, nf, coef, icd, c, sol, mh);

        //  copy the potentials into the array pot

        Get_Potential_V_From_sol(i3, nf, sol);

        //  calculate the deflection flux density distribution

        Get_Axial_Defl_Field_Functions(m1, mh);

        if(InputData[AI]->mesh.pot_output > 0)
            Write_Out_Potentials_at_Mesh_Nodes(1, mh);

        ++m0;
    }

    delete[] c;
    delete[] sol;
    delete[] coef;
    delete[] icd;
    delete[] FC;

    delete[] FG.fa;
}
//---------------------------------------------------------------------------
void Set_Ele_Fourier_Coefficients(FourierCoefficients FC[])
{
    double pi, pi2, theta0, theta1, theta2, vd1, vdef;
    int    k, m0, m1, mh, n;

    //  set pi and pi2

    pi  = 4.0*atan(1.0);
    pi2 = pi/2.0;

    //  loop for each harmonic

    m0 = 0;
    for (mh=1; mh <= 3; mh += 2)
    {
        m1 = mh - m0;
        FC[m1].am = new double[InputData[AI]->mesh.n_el+1];

        //  loop for a set of defl electrodes with same r-z coordinates

        for(n=1; n <= InputData[AI]->mesh.n_el; ++n)
        {
            FC[m1].am[n] = 0.0;

            //  loop for each defl electrode in azimuthal direction
            //  (range from 0.0 to theta2 of the last defl electrode)

            theta0 = 0.0;
            vd1    = InputData[AI]->defl_el[n].vdef[1];
            for(k=1; k <= InputData[AI]->defl_el[n].nt; ++k)
            {
                theta1 = InputData[AI]->defl_el[n].theta1[k]*pi/180.0;
                theta2 = InputData[AI]->defl_el[n].theta2[k]*pi/180.0;
                vdef   = InputData[AI]->defl_el[n].vdef  [k];

                FC[m1].am[n] += 2.0/pi2 * integrate_function
                                 (theta0, theta1, vd1, vdef, mh);
                FC[m1].am[n] += 2.0/pi2 * integrate_function
                                 (theta1, theta2, vdef, vdef, mh);

                theta0 = InputData[AI]->defl_el[n].theta2[k]*pi/180.0;
                vd1    = vdef;
            }

            //  compute FC[m1].am[] for he azimuthal range from
            //  theta2 of the last defl electrode to pi/2.0

            FC[m1].am[n] += 2.0/pi2 * integrate_function
                                      (theta0, pi2, vd1, 0.0, mh);
        }
        ++m0;
    }
}
//---------------------------------------------------------------------------
double integrate_function
    (double x1, double x2, double v1, double v2, int mh)
{
    double dx, dv, c1, c2, fm, smx1, smx2, cmx1, cmx2, a;

    //  set various constants

    dx = x2 - x1;
    dv = v2 - v1;
    c1 = v1 - dv*x1/dx;
    c2 = dv / dx;
    fm = (double)mh;

    //  calculate integration x * cos(mh*x)

    smx1 = sin(fm*x1);
    smx2 = sin(fm*x2);
    cmx1 = cos(fm*x1);
    cmx2 = cos(fm*x2);

    a    = (c1*(smx2-smx1) + c2*(x2*smx2-x1*smx1+(cmx2-cmx1)/fm))/fm;
    return a;
}
//---------------------------------------------------------------------------
void Generate_Coefficients_P
     (int mh, int nf, FGCoefficients FG, FourierCoefficients FC[],
      FEMCoefficients coef[], double c[])
{
    int   i3, i, j, k, l, la, lb, ir, ja, jb, ia, ib, k0, m1;
    double y;

    //  set i3 and m1

    i3 = InputData[AI]->mesh.i2 - 1;
    m1 = (mh == 1) ? 1 : 2;

    //  set f coefficients for first column of quadrilaterals

    Set_Coefficients_F(1, mh, FG.fa);

    //  do loops for each column of interior mesh-points

    for (j = 2; j <= InputData[AI]->mesh.j2; ++j)
    {
        //  set la, lb = range of equation numbers for off-axis mesh-points
        //  and lc     = equation number for axial mesh-point                */

        lb = (j-1)*i3;
        la = lb - i3 + 1;

        //  set contributions from (j-1)-th column of quadrilaterals

        k = 0;
        for (l = la; l <= lb; ++l)
        {
            coef[l].p0 = FG.fa[k+8] + FG.fa[k+20];
            coef[l].p1 = FG.fa[k+19];
            k += 10;
        }

        //  set f coefficients for j-th column of quadrilaterals

        Set_Coefficients_F(j, mh, FG.fa);

        //  add contributions from j-th column of quadrilaterals

        k = 0;
        for (l = la; l <= lb; ++l)
        {
            coef[l].p0 += FG.fa[k+5] + FG.fa[k+11];
            coef[l].p1 += FG.fa[k+12];
            coef[l].p2  = FG.fa[k+7];
            coef[l].p3  = FG.fa[k+6] + FG.fa[k+14];
            coef[l].p4  = FG.fa[k+13];
            k += 10;
        }
    }

    // for symmetrical case, compute contributions on right-hand boundary

    if(InputData[AI]->mesh.symmetry == 1)
    {
        lb = i3*InputData[AI]->mesh.j2;
        la = lb - i3 + 1;
        k  = 0;
        for (l = la; l <= lb; ++l)
        {
            coef[l].p0 = FG.fa[k+8]  + FG.fa[k+20];
            coef[l].p1 = FG.fa[k+19];
            coef[l].p2 = 0.0;
            coef[l].p3 = 0.0;
            coef[l].p4 = 0.0;
            k += 10;
        }
    }

    //  reset p2 to zero for mesh-points adjacent to outer r-boundary

    ir = nf -i3 + 1;
    for (l = 1; l <= ir; l += i3) coef[l].p2 = 0.0;

    //  reset p1 and p4 to zero for mesh-points adjacent to the axis

    for (l = i3; l <= nf; l += i3)  coef[l].p1 = coef[l].p4 = 0.0;

    //  initialise all elements of c to zero

    for (l = 1; l <= nf; ++l)  c[l] = 0.0;

    //  set coefficients c at mesh-points for deflection electrodes

    for (l = 1; l <= InputData[AI]->mesh.n_el; ++l)
    {
        ja = InputData[AI]->defl_el[l].ja;
        jb = InputData[AI]->defl_el[l].jb;
        ia = InputData[AI]->defl_el[l].ia;
        ib = InputData[AI]->defl_el[l].ib;
        y  = FC[m1].am[l];

        for (j = ja; j <= jb; ++j)
        {
            k0 = i3*(j-2) - 1;
            for (i = ia; i <= ib; ++i)
            {
                k = k0 + i;
                coef[k].p0 *= 1.e20;
                c[k]   = coef[k].p0*y;
            }
        }
    }
}
//---------------------------------------------------------------------------
void Set_Coefficients_F(int j, int mh, double fa[])
{
    double za[7], ra[7], d[25],
           z1, z2, z3, r1, r2, r3, b1, b2, b3, c1, c2, c3,
           det, r0, r1m, fm, fm1, x, y, x1, x2;
    int    i, l, k, ka, kb, kp, n;

    //  set harmonic number in double fm

    fm  = (double)mh;

    //  do loop for i quadrilaterals in the j-th column of quadrilaterals

    l  = 0;
    ka = (j-1)*InputData[AI]->mesh.i1 + 1;
    kb = ka + InputData[AI]->mesh.i1 - 2;

    for (k = ka; k <= kb; ++k)
    {
        kp = k + InputData[AI]->mesh.i1;
        za[1] = InputData[AI]->node[k   ].z;
        za[2] = InputData[AI]->node[k +1].z;
        za[3] = InputData[AI]->node[kp+1].z;
        za[4] = InputData[AI]->node[kp  ].z;
        za[5] = za[1];
        za[6] = za[2];
        ra[1] = InputData[AI]->node[k   ].r;
        ra[2] = InputData[AI]->node[k +1].r;
        ra[3] = InputData[AI]->node[kp+1].r;
        ra[4] = InputData[AI]->node[kp  ].r;

        ra[1] = pow(ra[1], fm);
        ra[2] = pow(ra[2], fm);
        ra[3] = pow(ra[3], fm);
        ra[4] = pow(ra[4], fm);
        ra[5] = ra[1];
        ra[6] = ra[2];

        //  loop for each of four triangular elements

        i = 0;
        for (n = 1; n<=4; ++n)
        {

            // set z and r coordinates of vertices of triangular element

            z1 = za[n];
            z2 = za[n+1];
            z3 = za[n+2];
            r1 = ra[n];
            r2 = ra[n+1];
            r3 = ra[n+2];

            //  set finite element coefficients for triangular element

            //  det = 2 * (area of triangle)
            //  r0  = the distance between centre of triangle and axis z
            //  r1m = r0**(1/mh)
            //  x   = r1m/det
            //  y   = (det*mh/(3*r1m))**2
            //  x1  = r0**(2/mh-1)/det
            //  x2  = mh*r0**(1-1/mh)

            b1 = r2-r3;
            b2 = r3-r1;
            b3 = r1-r2;
            c1 = z3-z2;
            c2 = z1-z3;
            c3 = z2-z1;
            det  = b1*c2-b2*c1;
            r0   = (r1+r2+r3)/3.0;
            fm1  = 1.0/fm;
            r1m  = pow(r0, fm1);
            x    = r1m/det;
            y    = fm*fm/(9.0*x*x);
            x1   = x*r1m / r0;
            x2   = fm*r0/r1m;

            c1 = c1*x2;
            c2 = c2*x2;
            c3 = c3*x2;
            d[i+1] = (b1*b1+c1*c1+y)*x1;
            d[i+2] = (b1*b2+c1*c2+y)*x1;
            d[i+3] = (b1*b3+c1*c3+y)*x1;
            d[i+4] = (b2*b2+c2*c2+y)*x1;
            d[i+5] = (b2*b3+c2*c3+y)*x1;
            d[i+6] = (b3*b3+c3*c3+y)*x1;

            i += 6;
        }

        //  set finite element coefficients for quadrilateral area

        fa[l+1] = d[ 1] + d[18] + d[22];
        fa[l+2] = d[ 2] + d[23];
        fa[l+3] = d[ 3] + d[15];
        fa[l+4] = d[17] + d[20];
        fa[l+5] = d[ 4] + d[ 7] + d[24];
        fa[l+6] = d[ 5] + d[ 8];
        fa[l+7] = d[ 9] + d[21];
        fa[l+8] = d[ 6] + d[10] + d[13];
        fa[l+9] = d[11] + d[14];
        fa[l+10]= d[12] + d[16] + d[19];

        l += 10;
    }
}
//---------------------------------------------------------------------------
void Initialize_FieldCOM_Memory()
{
    InputData[AI]->node       = 0;
    InputData[AI]->lens_pl    = 0;
    InputData[AI]->lens_coil  = 0;
    InputData[AI]->lens_el    = 0;
    InputData[AI]->lens_diel  = 0;
    InputData[AI]->defl_coil  = 0;
    InputData[AI]->defl_fe    = 0;
    InputData[AI]->defl_el    = 0;
    InputData[AI]->AF         = 0;
}
//---------------------------------------------------------------------------
void Free_FieldCOM_Memory()
{
    if(InputData[AI]->node      != NULL) delete[] InputData[AI]->node;;
    if(InputData[AI]->lens_pl   != NULL) delete[] InputData[AI]->lens_pl;
    if(InputData[AI]->lens_coil != NULL) delete[] InputData[AI]->lens_coil;
    if(InputData[AI]->lens_el   != NULL) delete[] InputData[AI]->lens_el;
    if(InputData[AI]->lens_diel != NULL) delete[] InputData[AI]->lens_diel;
    if(InputData[AI]->defl_coil != NULL) delete[] InputData[AI]->defl_coil;
    if(InputData[AI]->defl_fe   != NULL) delete[] InputData[AI]->defl_fe;
    if(InputData[AI]->defl_el   != NULL) delete[] InputData[AI]->defl_el;
    if(InputData[AI]->AF        != NULL) delete[] InputData[AI]->AF;
}
//---------------------------------------------------------------------------
void Initialize_Mesh_Memory()
{
        InputData[AI]->mesh.ja = 0;
        InputData[AI]->mesh.ia = 0;
        InputData[AI]->mesh.iele = 0;
        InputData[AI]->mesh.ielea = 0;

        InputData[AI]->mesh.ln_start = 0;
        InputData[AI]->mesh.ln_end = 0;

        InputData[AI]->mesh.za = 0;
        InputData[AI]->mesh.epmu = 0;
        InputData[AI]->mesh.cj = 0;
}
//---------------------------------------------------------------------------
void Free_Mesh_Memory()
{
        if(InputData[AI]->mesh.ja    != NULL) delete[] InputData[AI]->mesh.ja;
        if(InputData[AI]->mesh.ia    != NULL) delete[] InputData[AI]->mesh.ia;
        if(InputData[AI]->mesh.iele  != NULL) delete[] InputData[AI]->mesh.iele;
        if(InputData[AI]->mesh.ielea != NULL) delete[] InputData[AI]->mesh.ielea;

        if(InputData[AI]->mesh.ln_start != NULL) delete[] InputData[AI]->mesh.ln_start;
        if(InputData[AI]->mesh.ln_end   != NULL) delete[] InputData[AI]->mesh.ln_end;

        if(InputData[AI]->mesh.za   != NULL) delete[] InputData[AI]->mesh.za;
        if(InputData[AI]->mesh.epmu != NULL) delete[] InputData[AI]->mesh.epmu;
        if(InputData[AI]->mesh.cj   != NULL) delete[] InputData[AI]->mesh.cj;
}




