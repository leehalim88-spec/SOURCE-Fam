//---------------------------------------------------------------------------
#include <vcl.h>
#include <stdio.h>
#pragma hdrstop

#include "AberMain.h"
#include "ChildWin.h"
#include "AberIO.h"
#include "AberCOM.h"
#include "AberBatch.h"
#include "EleLens.h"
#include "MagLens.h"
#include "Deflector.h"

String  ValidKeyword[56];

//---------------------------------------------------------------------------
void Set_Valid_Keywords()
{
    ValidKeyword[0] = "TITLE";
    ValidKeyword[1] = "OUTPUT PARAXIAL RAYS";
    ValidKeyword[2] = "OUTPUT AXIAL FIELDS";
    ValidKeyword[3] = "LENS PROPERTIES";
    ValidKeyword[4] = "TERMINAL DISPLAY";

    ValidKeyword[5] = "NUMBER OF INTERVALS";
    ValidKeyword[6] = "OBJECT PLANE";
    ValidKeyword[7] = "IMAGE PLANE";
    ValidKeyword[8] = "IMAGE PLANES";
    ValidKeyword[9] = "SOURCE SIZE";
    ValidKeyword[10]= "APERTURE ANGLE";
    ValidKeyword[11]= "APERTURE ANGLE AT IMAGE PLANE";
    ValidKeyword[12]= "APERTURE ANGLE AT OBJECT PLANE";
    ValidKeyword[13] = "SHAPED BEAM";
    ValidKeyword[14] = "SHAPED BEAM AT IMAGE PLANE";
    ValidKeyword[15] = "SHAPED BEAM AT OBJECT PLANE";
    ValidKeyword[16] = "MAIN FIELD";
    ValidKeyword[17] = "SUB FIELD";
    ValidKeyword[18] = "TERTIARY FIELD";
    ValidKeyword[19] = "BEAM VOLTAGE";
    ValidKeyword[20] = "ENERGY SPREAD";
    ValidKeyword[21] = "REAL APERTURE PLANE";
    ValidKeyword[22] = "REAL APERTURE DIAMETER";
    ValidKeyword[23] = "VIRTUAL APERTURE PLANE";

    ValidKeyword[24] = "MAGNETIC LENS";
    ValidKeyword[25] = "MAGNETIC LENSES";
    ValidKeyword[26] = "ELECTROSTATIC LENS";
    ValidKeyword[27] = "ELECTROSTATIC LENSES";
    ValidKeyword[28] = "ELECTRODE POTENTIAL";

    ValidKeyword[29] = "MAGNETIC MAIN DEFLECTOR";
    ValidKeyword[30] = "MAGNETIC MAIN DEFLECTORS";
    ValidKeyword[31] = "ELECTROSTATIC MAIN DEFLECTOR";
    ValidKeyword[32] = "ELECTROSTATIC MAIN DEFLECTORS";
    ValidKeyword[33] = "MAGNETIC SUB DEFLECTOR";
    ValidKeyword[34] = "MAGNETIC SUB DEFLECTORS";
    ValidKeyword[35] = "ELECTROSTATIC SUB DEFLECTOR";
    ValidKeyword[36] = "ELECTROSTATIC SUB DEFLECTORS";
    ValidKeyword[37] = "MAGNETIC TERTIARY DEFLECTOR";
    ValidKeyword[38] = "MAGNETIC TERTIARY DEFLECTORS";
    ValidKeyword[39] = "ELECTROSTATIC TERTIARY DEFLECTOR";
    ValidKeyword[40] = "ELECTROSTATIC TERTIARY DEFLECTORS";

    ValidKeyword[41] = "COLUMN MAGNIFICATION";
    ValidKeyword[42] = "INTERVAL ADJUSTABLE";
    ValidKeyword[43] = "MANUAL FOCUS";

    ValidKeyword[44] = "CATHODE LENS";
    ValidKeyword[45] = "CATHODE B";
    ValidKeyword[46] = "CATHODE R/OBJECT R";

    ValidKeyword[47] = "ASYMPTOTIC OBJECT PLANE";
    ValidKeyword[48] = "ASYMPTOTIC IMAGE PLANE";
    ValidKeyword[49] = "ASYMPTOTIC IMAGE PLANES";

    ValidKeyword[50] = "NUMBER OF INTERMEDIATE CROSSOVERS";
    ValidKeyword[51] = "NUMBER OF INTERMEDIATE IMAGES";

    ValidKeyword[52] = "RADIAL SLOPE OF WB";
    ValidKeyword[53] = "CIRCUM SLOPE OF WB";

    ValidKeyword[54] = "MAXIMUM NUMBER OF INTERMEDIATE CROSSOVERS";
    ValidKeyword[55] = "MAXIMUM NUMBER OF INTERMEDIATE IMAGES";
}
//---------------------------------------------------------------------------
int isblank_line (char *string)
{
    char *p = string;

    while(*p != '\0')
    {
        if(isspace(*p))
        {
            ++p;
            continue;
        }
        return 0;
    }
    return 1;
}
//---------------------------------------------------------------------------
int is_line_starting_non_character (char *string)
{
    char *p = string;

    while(*p != '\0')
    {
        if(isspace(*p))
        {
            ++p;
            continue;
        }
        if(!isalpha(*p))    return 1;
        else                return 0;
    }
    return 0;
}
//---------------------------------------------------------------------------
void Read_Aber_Input_Data()
{
    int    i, flag_ob, flag_im, int_image, key_line;
    double mcr_req;
    String InData, message, InDataS[251];

    //  clear the list box of active InputData window

    InputData[AI]->ListBox1->Clear();

    //  display the 1st event in the list box of active InputData window

    InputData[AI]->ListBox1->Items->Add
     ("Reading input data from input file: " + InputData[AI]->Caption);
    InputData[AI]->ListBox1->Update();

    //  extract the current directory

    InputData[AI]->DirName = ExtractFileDir(InputData[AI]->Caption);


    //  initialize focus data

    Initialize_Focus_Data ();


    //  reading data from input data file (.dat)

    Read_Electrode_Potentials ();

    Check_Aber_Required_Keywords();
    Check_Aber_Common_Keywords();


    Read_Output_Mode("TITLE", &InData);
    InputData[AI]->focus.title = InData;

    Read_Output_Mode("OUTPUT PARAXIAL RAYS", &InData);
    InputData[AI]->focus.outray = (InData.UpperCase() == "ON")? 1 : 0;

    Read_Output_Mode("OUTPUT AXIAL FIELDS", &InData);
    InputData[AI]->focus.outfield = (InData.UpperCase() == "ON")? 1 : 0;

    Read_Output_Mode("LENS PROPERTIES", &InData);
    InputData[AI]->focus.outlens = (InData.UpperCase() == "ON")? 1 : 0;

    Read_Output_Mode("INTERVAL ADJUSTABLE", &InData);
    InputData[AI]->focus.df = (InData.UpperCase() == "ON")? 0.1 : 0.0;

    if(InputData[AI]->focus.df == 0.0)
    {
        key_line = Read_Focus_Data("INTERVAL ADJUSTABLE", InDataS);

        if(key_line && Check_Valid_Data(InDataS[1]))
                InputData[AI]->focus.df = InDataS[1].ToDouble();
    }

    Read_Output_Mode("CATHODE LENS", &InData);
    InputData[AI]->type.n_clens = (InData.UpperCase() == "ON")? 1 : 0;

    if ( InputData[AI]->type.n_clens == 0)
    {
        key_line = Read_Focus_Data("CATHODE B",          InDataS);

        if(key_line && Check_Valid_Data(InDataS[1]))
                InputData[AI]->focus.bc = InDataS[1].ToDouble();

        key_line = Read_Focus_Data("CATHODE R/OBJECT R", InDataS);

        if(key_line && Check_Valid_Data(InDataS[1]))
                InputData[AI]->focus.rco = InDataS[1].ToDouble();
    }

    if ( InputData[AI]->type.n_clens == 0)
    {
        key_line = Read_Focus_Data("RADIAL SLOPE OF WB",   InDataS);

        if(key_line && Check_Valid_Data(InDataS[1]))
                InputData[AI]->focus.slope_br = InDataS[1].ToDouble();

        key_line = Read_Focus_Data("CIRCUM SLOPE OF WB",   InDataS);

        if(key_line && Check_Valid_Data(InDataS[1]))
                InputData[AI]->focus.slope_bc = InDataS[1].ToDouble();
    }


    InputData[AI]->type.nasymp_ob = InputData[AI]->type.nasymp_im = 0;

    flag_ob = Read_Focus_Data("OBJECT PLANE",   InDataS);
    if( flag_ob == 0)
        InputData[AI]->type.nasymp_ob = Read_Focus_Data("ASYMPTOTIC OBJECT PLANE",  InDataS);

    if(Check_Valid_Data(InDataS[1]))
        InputData[AI]->focus.zoa = InDataS[1].ToDouble()*1.e-3;

    flag_im = InputData[AI]->focus.mcr = Read_Focus_Data("IMAGE PLANE", InDataS);
    if( flag_im == 0)
        InputData[AI]->type.nasymp_ob = InputData[AI]->focus.mcr = Read_Focus_Data("ASYMPTOTIC IMAGE PLANE",  InDataS);

    for(int i=1; i<= InputData[AI]->focus.mcr; ++i)
        if(Check_Valid_Data(InDataS[i]))
                InputData[AI]->focus.zcr[i] = InDataS[i].ToDouble()*1.e-3;

    if(InputData[AI]->focus.mcr > 0) InputData[AI]->focus.zia = InputData[AI]->focus.zcr[InputData[AI]->focus.mcr];
    else
    {
        if(AberBatch_Form->RunClick == 1)
                throw Exception(": Image Plane is not defined");
    }

    InputData[AI]->focus.mcr_ori = InputData[AI]->focus.mcr;
    if(InputData[AI]->focus.mcr == 1)
    {
        int_image = Read_Focus_Data("NUMBER OF INTERMEDIATE CROSSOVER",   InDataS);
        if(int_image == 0)
        int_image = Read_Focus_Data("NUMBER OF INTERMEDIATE IMAGE",   InDataS);

//        if(int_image > 0 && Check_Valid_Data(InDataS[1])) InputData[AI]->focus.mcr_req = InDataS[1].ToInt()+1;
        if(int_image > 0)
        {
                if(InDataS[1] == "ARBITRAY")
                        InputData[AI]->focus.mcr_arb = 1;
                else if(Check_Valid_Data(InDataS[1]))
                        InputData[AI]->focus.mcr_req = InDataS[1].ToInt()+1;
        }
        else
        {
                int_image = Read_Focus_Data("MAXIMUM NUMBER OF INTERMEDIATE CROSSOVER",   InDataS);
                if(int_image == 0)
                int_image = Read_Focus_Data("MAXIMUM NUMBER OF INTERMEDIATE IMAGE",   InDataS);

                if(int_image > 0 && Check_Valid_Data(InDataS[1]))
                {
                        InputData[AI]->focus.mcr_req = InDataS[1].ToInt()+1;
                        InputData[AI]->focus.mcr_max = 1;
                }
        }
    }


    key_line = Read_Focus_Data("SOURCE SIZE", InDataS);
    if(key_line && Check_Valid_Data(InDataS[1]))
        InputData[AI]->focus.source_size = InDataS[1].ToDouble()*1.e-6;

    key_line = Read_Focus_Data("APERTURE ANGLE AT OBJECT PLANE", InDataS);
    if(key_line && Check_Valid_Data(InDataS[1]))
        InputData[AI]->focus.alpha_o = InDataS[1].ToDouble()*1.e-3;

    if(InputData[AI]->focus.alpha_o == 0.0)
    {
        key_line = Read_Focus_Data("APERTURE ANGLE AT IMAGE PLANE", InDataS);
        if(key_line && Check_Valid_Data(InDataS[1]))
                InputData[AI]->focus.alpha = InDataS[1].ToDouble()*1.e-3;
    }

    if(InputData[AI]->focus.alpha + InputData[AI]->focus.alpha_o  == 0.0)
    {
     key_line = Read_Focus_Data("APERTURE ANGLE", InDataS);
     if(key_line && Check_Valid_Data(InDataS[1]))
        InputData[AI]->focus.alpha = InDataS[1].ToDouble()*1.e-3;
    }


    key_line = Read_Focus_Data("SHAPED BEAM AT OBJECT PLANE", InDataS);
    if(key_line && Check_Valid_Data(InDataS[1]))
        InputData[AI]->focus.fb_o = InDataS[1].ToDouble()*1.e-3;

    if(InputData[AI]->focus.fb_o == 0.0)
    {
        key_line = Read_Focus_Data("SHAPED BEAM AT IMAGE PLANE", InDataS);
        if(key_line && Check_Valid_Data(InDataS[1]))
                InputData[AI]->focus.fb = InDataS[1].ToDouble()*1.e-3;
    }

    if(InputData[AI]->focus.fb + InputData[AI]->focus.fb_o  == 0.0)
    {
        key_line = Read_Focus_Data("SHAPED BEAM", InDataS);
        if(key_line && Check_Valid_Data(InDataS[1]))
                InputData[AI]->focus.fb = InDataS[1].ToDouble()*1.e-3;
    }


    key_line = Read_Focus_Data("COLUMN MAGNIFICATION", InDataS);
    if(key_line && Check_Valid_Data(InDataS[1]))
        InputData[AI]->focus.mag = InDataS[1].ToDouble();


    key_line = Read_Focus_Data("MAIN FIELD", InDataS);
    if(key_line && Check_Valid_Data(InDataS[1]))
        InputData[AI]->focus.fm = InDataS[1].ToDouble()*1.e-3;

    key_line = Read_Focus_Data("SUB FIELD", InDataS);
    if(key_line && Check_Valid_Data(InDataS[1]))
        InputData[AI]->focus.fs = InDataS[1].ToDouble()*1.e-3;

    key_line = Read_Focus_Data("TERTIARY FIELD", InDataS);
    if(key_line && Check_Valid_Data(InDataS[1]))
        InputData[AI]->focus.ft = InDataS[1].ToDouble()*1.e-3;


    key_line = Read_Focus_Data("BEAM VOLTAGE", InDataS);
    if(key_line && Check_Valid_Data(InDataS[1]))
        InputData[AI]->focus.va0 = InDataS[1].ToDouble();

    key_line = Read_Focus_Data("ENERGY SPREAD", InDataS);
    if(key_line && Check_Valid_Data(InDataS[1]))
        InputData[AI]->focus.dv = InDataS[1].ToDouble();

    key_line = Read_Focus_Data("REAL APERTURE PLANE", InDataS);
    if(key_line && Check_Valid_Data(InDataS[1]))
        InputData[AI]->focus.zap = InDataS[1].ToDouble()*1.e-3;

    if(InputData[AI]->focus.nap == 0)
    {
        key_line = Read_Focus_Data("VIRTUAL APERTURE PLANE", InDataS);
        if(key_line && Check_Valid_Data(InDataS[1]))
                InputData[AI]->focus.zap = InDataS[1].ToDouble()*1.e-3;
    }
    else
    {
        key_line = Read_Focus_Data("REAL APERTURE DIAMETER", InDataS);
        if(key_line && Check_Valid_Data(InDataS[1]))
                InputData[AI]->focus.ap_dia = InDataS[1].ToDouble()*1.e-3;
    }

    key_line = Read_Focus_Data("NUMBER OF INTERVALS", InDataS);
    if(key_line && Check_Valid_Data(InDataS[1]))
        InputData[AI]->column.nj = InDataS[1].ToInt()+1;
    InputData[AI]->column.nj3= 3*InputData[AI]->column.nj;
    InputData[AI]->column.nj_ini = InputData[AI]->column.nj;

    //  check focus data

    Check_Focus_Data ();


    //  read electrostatic and magnetic lenses data

   InputData[AI]->column.nlev = Get_Element_Number("ELECTROSTATIC LENS", InDataS);
    if(InputData[AI]->column.nlev > 0)
    {
        InputData[AI]->elens = new EleLens[InputData[AI]->column.nlev+1];
        for(i=1; i <= InputData[AI]->column.nlev; ++i)
            InputData[AI]->elens[i].Read_Ele_Lens_Data(i, InDataS[i]);
    }

    InputData[AI]->column.nleb = Get_Element_Number("MAGNETIC LENS", InDataS);
    if(InputData[AI]->column.nleb > 0)
    {
        InputData[AI]->mlens = new MagLens[InputData[AI]->column.nleb+1];
        for(i=1; i <= InputData[AI]->column.nleb; ++i)
            InputData[AI]->mlens[i].Read_Mag_Lens_Data(i, InDataS[i]);

        Set_Magnetic_Lens_Links();
    }

    if(InputData[AI]->column.nlev + InputData[AI]->column.nleb == 0)
        throw Exception(": No focusing lens is defined");

    if(InputData[AI]->column.nlev == 0 && InputData[AI]->focus.va0 == 0.0)
        throw Exception(": Beam Voltage must be defined for pure magnetic focusing case");

    //  read main-field deflectors data

    InputData[AI]->type.nmain = "";
    InputData[AI]->column.ndem = 0;
    if(InputData[AI]->focus.fm > 0.0)
    {
        InputData[AI]->column.ndem = Get_Element_Number("MAGNETIC MAIN DEFLECTOR", InDataS);
        if(InputData[AI]->column.ndem > 0) InputData[AI]->type.nmain = "magdef";
        else
        {
            InputData[AI]->column.ndem = Get_Element_Number("ELECTROSTATIC MAIN DEFLECTOR", InDataS);
            if(InputData[AI]->column.ndem > 0) InputData[AI]->type.nmain = "eledef";
        }

        if(InputData[AI]->column.ndem > 0)
        {
            InputData[AI]->maindef = new Deflector[InputData[AI]->column.ndem+1];
            for(i=1; i <= InputData[AI]->column.ndem; ++i)
                InputData[AI]->maindef[i].Read_Deflector_Data(i, InDataS[i]);
        }
        else
            throw Exception(": Main Field is defined, but main-field deflectors are not found");
    }

    //  read sub-field deflectors data

    InputData[AI]->type.nsub = "";
    InputData[AI]->column.ndes = 0;
    if(InputData[AI]->focus.fs > 0.0)
    {
        InputData[AI]->column.ndes = Get_Element_Number("MAGNETIC SUB DEFLECTOR", InDataS);
        if(InputData[AI]->column.ndes > 0) InputData[AI]->type.nsub = "magdef";
        else
        {
            InputData[AI]->column.ndes = Get_Element_Number("ELECTROSTATIC SUB DEFLECTOR", InDataS);
            if(InputData[AI]->column.ndes > 0) InputData[AI]->type.nsub = "eledef";
        }

        if(InputData[AI]->column.ndes > 0)
        {
            InputData[AI]->subdef = new Deflector[InputData[AI]->column.ndes+1];
            for(i=1; i <= InputData[AI]->column.ndes; ++i)
                InputData[AI]->subdef[i].Read_Deflector_Data(i, InDataS[i]);
        }
        else
            throw Exception(": Sub Field is defined, but sub-field deflectors are not found");
    }

    //  read tertiary-field deflectors data

    InputData[AI]->type.ntert = "";
    InputData[AI]->column.ndet = 0;
    if(InputData[AI]->focus.ft > 0.0)
    {
        InputData[AI]->column.ndet = Get_Element_Number("MAGNETIC TERTIARY DEFLECTOR", InDataS);
        if(InputData[AI]->column.ndet > 0) InputData[AI]->type.ntert = "magdef";
        else
        {
            InputData[AI]->column.ndet = Get_Element_Number("ELECTROSTATIC TERTIARY DEFLECTOR", InDataS);
            if(InputData[AI]->column.ndet > 0) InputData[AI]->type.ntert = "eledef";
        }

        if(InputData[AI]->column.ndet > 0)
        {
            InputData[AI]->tertdef = new Deflector[InputData[AI]->column.ndet+1];
            for(i=1; i <= InputData[AI]->column.ndet; ++i)
                InputData[AI]->tertdef[i].Read_Deflector_Data(i, InDataS[i]);
        }
        else
            throw Exception(": Tertiary Field is defined, but tertiary-field deflectors are not found");
    }



    //  ***** read original focusing and deflection field functions *****

    //  read input axial potential distribution of electrostatic lenses


    for(i=1; i <= InputData[AI]->column.nlev; ++i) InputData[AI]->elens[i].Read_unitV(i);

    //  read input axial flux density distribution of magnetic lenses

    for(i=1; i <= InputData[AI]->column.nleb; ++i) InputData[AI]->mlens[i].Read_B(i);


    //  read input axial main deflection functions

    for(i=1; i <= InputData[AI]->column.ndem; ++i)
        InputData[AI]->maindef[i].Read_Deflection_Functions(i);

    //  read input axial sub deflection functions

    for(i=1; i <= InputData[AI]->column.ndes; ++i)
        InputData[AI]->subdef[i].Read_Deflection_Functions(i);

    //  read input axial tertiary deflection functions

    for(i=1; i <= InputData[AI]->column.ndet; ++i)
        InputData[AI]->tertdef[i].Read_Deflection_Functions(i);
}
//---------------------------------------------------------------------------
void Initialize_Focus_Data ()
{
    InputData[AI]->epot.flag  = 0;
    InputData[AI]->epot.num   = 0;
    InputData[AI]->epot.start = 0;
    InputData[AI]->epot.end   = 0;

    for(int i=0; i <= 50; ++i)
    {
     InputData[AI]->epot.name[i]   = "";
     InputData[AI]->epot.status[i] = "";
     InputData[AI]->epot.link[i]   = "";
    }

    InputData[AI]->focus.title    = "";
    InputData[AI]->focus.outray   = 0;
    InputData[AI]->focus.outfield = 0;
    InputData[AI]->focus.outlens  = 0;
    InputData[AI]->focus.mcr      = 0;
    InputData[AI]->focus.mcr_req  = 0;
    InputData[AI]->focus.mcr_new  = 0;
    InputData[AI]->focus.mcr_max  = 0;
    InputData[AI]->focus.mcr_arb  = 0;
    InputData[AI]->focus.nap      = 0;

    InputData[AI]->focus.zoa           = 0.0;
    InputData[AI]->focus.zia           = 0.0;
    InputData[AI]->focus.source_size   = 0.0;
    InputData[AI]->focus.alpha_o       = 0.0;
    InputData[AI]->focus.alpha         = 0.0;
    InputData[AI]->focus.fb_o          = 0.0;
    InputData[AI]->focus.fb            = 0.0;
    InputData[AI]->focus.fm            = 0.0;
    InputData[AI]->focus.fs            = 0.0;
    InputData[AI]->focus.ft            = 0.0;
    InputData[AI]->focus.va0           = 0.0;
    InputData[AI]->focus.dv            = 0.0;
    InputData[AI]->focus.vi            = 0.0;
    InputData[AI]->focus.zap           = 0.0;
    InputData[AI]->focus.ap_dia        = 0.0;
    InputData[AI]->focus.mag           = 0.0;
    InputData[AI]->focus.df            = 0.0;
    InputData[AI]->focus.bc            = 0.0;
    InputData[AI]->focus.rco           = 0.0;
    InputData[AI]->focus.slope_br      = 0.0;
    InputData[AI]->focus.slope_bc      = 0.0;

    InputData[AI]->column.nj = 201;
    InputData[AI]->column.nj3= 3*InputData[AI]->column.nj;
    InputData[AI]->column.nj_ini = InputData[AI]->column.nj;
}
//---------------------------------------------------------------------------
void Read_Electrode_Potentials ()
{
    int    i, j, j_end, k, k1, link_found, SubNum;
    String line, InDataS[251], message, ratio_s;

    InputData[AI]->epot.ratio = new double[251];
    InputData[AI]->epot.vele  = new double[251];

    // find a line starting with "electrode potential"

    int LineNumber = Find_Line("ELECTRODE POTENTIAL");

    if(LineNumber)
    {
        //  set electrostatic lens potentail flag to 1

        InputData[AI]->epot.flag = 1;

        //  store the line_number of this line
        //  initialize line number of end of poential section

        InputData[AI]->epot.start =  InputData[AI]->epot.end = LineNumber;

        //  read symbolic name, value and status of each potential

        i = 0;  //  initialize the number of electrode poentials

        j_end = InputData[AI]->RichEdit1->Lines->Count;
        for(j=LineNumber; j < j_end; ++j)
        {
            line = Trim((InputData[AI]->RichEdit1->Lines->
                    Strings[j]).UpperCase());

            ++InputData[AI]->epot.end;

            // skip blank and comment lines

            if(line.Length() == 0 || line.Pos("//") == 1) continue;

            if(Find_Valid_Aber_Keyword(line) || j == j_end-1) break;

            InputData[AI]->epot.ratio[++i] = 1.0;


            SubNum = Set_Substrings(line, InDataS);

            if(SubNum == 2)
            {
                InputData[AI]->epot.name[i] = InDataS[1];

                link_found = (Check_Valid_Data (InDataS[2]) == 1) ? 0 : 1;

                if(link_found == 0)
                {
                    InputData[AI]->epot.vele[i] = InDataS[2].ToDouble();
                    InputData[AI]->epot.link[i] = InputData[AI]->epot.name[i];
                }
                else
                {
                    if( isalpha(InDataS[2].c_str()[0]) )
                        InputData[AI]->epot.link[i] = InDataS[2];
                    else if( isdigit(InDataS[2].c_str()[0])
                        || InDataS[2].c_str()[0] != '.'
                        || InDataS[2].c_str()[0] != '-' )
                    {
                        ratio_s ="";
                        for(k=1; k <= InDataS[2].Length(); ++k)
                            if( !isalpha(InDataS[2].c_str()[k-1]) )
                                ratio_s = ratio_s + InDataS[2][k];
                            else
                            {
                                k1 = k;
                                break;
                            }

                            InputData[AI]->epot.ratio[i] = ratio_s.ToDouble();

                            for(k=k1; k <= InDataS[2].Length(); ++k)
                                InputData[AI]->epot.link[i] = InputData[AI]->epot.link[i] +  InDataS[2][k];

                    }
                    else
                        throw Exception(": Invalid ratio for electrode potential:" + InputData[AI]->epot.name[i]);
                }
            }
            else if(SubNum== 3)
            {
                InputData[AI]->epot.name[i] = InputData[AI]->epot.link[i] =InDataS[1];

                if( !Check_Valid_Data (InDataS[2]) )
                    throw Exception(": Status must not be defined for dependant potential:" + InputData[AI]->epot.name[i]);

                InputData[AI]->epot.vele[i]   = InDataS[2].ToDouble();
                InputData[AI]->epot.status[i] = InDataS[3];
            }
            else
            {
                InputData[AI]->epot.name[i] = InDataS[1];
                throw Exception(": Electrode potential " + InputData[AI]->epot.name[i] +" is wrongly defined");
            }
        }

        if(i == 0)
            throw Exception(": Electrode potentials are NOT defined");

        //  set the number of the defined electrode potentials

        InputData[AI]->epot.num = i;
    }

    Set_Dependent_Potentials ();
}
//---------------------------------------------------------------------------
int Find_Valid_Aber_Keyword(String line)
{
    for(int kn=0; kn < 56; ++kn)
    {
        int keyword_pos = line.Pos(ValidKeyword[kn]);
        if(keyword_pos == 1) return 1;
    }
    return 0;
}
//---------------------------------------------------------------------------
void Set_Dependent_Potentials ()
{
    int i, j, valid_link;
    String message;

    //  set the potential values which is defined by the ratio and link

    for(i=1; i <= InputData[AI]->epot.num; ++i)
    {
        if(InputData[AI]->epot.link[i] != InputData[AI]->epot.name[i] )
        {
            valid_link = 0;
            for(j=1; j <= InputData[AI]->epot.num; ++j)
                if( InputData[AI]->epot.link[i] == InputData[AI]->epot.name[j] )
                {
                    InputData[AI]->epot.vele[i] = InputData[AI]->epot.ratio[i]*InputData[AI]->epot.vele[j];

                    InputData[AI]->epot.status[i] = InputData[AI]->epot.status[j];

                    valid_link = 1;
                    break;
                }

            if(valid_link == 0)
                throw Exception(": Unknown Link Name: " + InputData[AI]->epot.link[i] + " for electrode potential " + InputData[AI]->epot.name[i]);
        }
    }
}
//---------------------------------------------------------------------------
void Check_Aber_Required_Keywords()
{
    if( !Find_Line("OBJECT PLANE") && !Find_Line("ASYMPTOTIC OBJECT PLANE"))
        throw Exception (": OBJECT PLANE is not defined");

//    if( !Find_Line("IMAGE PLANE") )
//        throw Exception (": IMAGE PLANE is not defined");


//    if( !Find_Line("APERTURE ANGLE") )
//        throw Exception (": APERTURE ANGLE is not defined");
}
//---------------------------------------------------------------------------
int Find_Line (String keyword)
{
    int     i, keyword_pos, LineNumber = 0;
    String  line;

    //  do loop for each line of input data file

    for(i=0; i < InputData[AI]->RichEdit1->Lines->Count; ++i)
    {
     line = Trim((InputData[AI]->RichEdit1->Lines->Strings[i])
                .UpperCase());

     // find a line starting with keyword

     keyword_pos = line.Pos(keyword);

     if(keyword_pos != 1) continue;
     else
     {
      LineNumber = i+1;
      break;
     }
    }
    return LineNumber;
}
//---------------------------------------------------------------------------
void Check_Aber_Common_Keywords()
{
    int     i, kn, keyword_pos;
    String  line, wrong_keyword, unknown;

    //  do loop for each line of input data file

    for(i=0; i < InputData[AI]->RichEdit1->Lines->Count; ++i)
    {
        line = Trim((InputData[AI]->RichEdit1->Lines->Strings[i])
                .UpperCase());

        // skip lines specifying the electrode potentials

        if(InputData[AI]->epot.flag == 1 && (i+1) > InputData[AI]->epot.start && (i+1) <= InputData[AI]->epot.end) continue;

        if(line.Length() == 0 || line.Pos("//") == 1) continue;

        // skip blank and comment lines

        if(line.Length() == 0 || line.Pos("//") == 1) continue;

        // skip data line

        if(is_line_starting_non_character(line.c_str()) == 1) continue;

        // check this line against the valid keyword list

        for(kn=0; kn < 56; ++kn)
        {
            keyword_pos = line.Pos(ValidKeyword[kn]);
            if(keyword_pos == 1) break;
        }

        if(keyword_pos == 1) continue;
        else
        {
            InputData[AI]->ListBox1->Items->
            Add(InputData[AI]->RichEdit1->Lines->Strings[i]);
            InputData[AI]->ListBox1->Update();

            InputData[AI]->Error_Line = InputData[AI]->RichEdit1->Lines->Strings[i];

            Highlight_Error_Line(InputData[AI]->RichEdit1, 1);

            throw Exception (": Unknown Keyword on line "+IntToStr(i+1));
        }
    }
}
//---------------------------------------------------------------------------
void Highlight_Error_Line(TRichEdit* RichEdit1, int k)
{
        int StartPos, ToEnd, FoundAt;

        StartPos = 0;

        // ToEnd is the length from StartPos
        // to the end of the text in the rich edit control

        ToEnd = RichEdit1->Text.Length() - StartPos;

        FoundAt = RichEdit1->FindText(InputData[AI]->Error_Line, StartPos, ToEnd, TSearchTypes() >> stMatchCase);

        if (FoundAt != -1)
        {
                if(k == 1) RichEdit1->SetFocus();
                RichEdit1->SelStart = FoundAt;
                RichEdit1->SelLength = InputData[AI]->Error_Line.Length();
                RichEdit1->SelAttributes->Color = clRed;

                InputData[AI]->Sel_Start  = RichEdit1->SelStart;
                InputData[AI]->Sel_Length = RichEdit1->SelLength;

                RichEdit1->SelLength = 0;
        }
}
//---------------------------------------------------------------------------
void Sort_Out_Input_Lines(TRichEdit* RichEdit1, int k)
{
        int i, cc, StartPos, ToEnd, FoundAt;
        String comment_line;

        RichEdit1->Visible = false;

        RichEdit1->SelStart = 0;
        RichEdit1->SelLength = RichEdit1->Text.Length();
        RichEdit1->SelAttributes->Color = clWindowText;

        for(i=0; i < RichEdit1->Lines->Count; ++i)
        {
                StartPos = 0;
                ToEnd = RichEdit1->Text.Length() - StartPos;

                cc = RichEdit1->Lines->Strings[i].Pos("//");
                if(cc == 0) continue;

                comment_line = RichEdit1->Lines->Strings[i].SubString(cc, RichEdit1->Lines->Strings[i].Length()-cc+1);

                FoundAt = RichEdit1->FindText(comment_line, StartPos, ToEnd, TSearchTypes() >> stMatchCase);

                if (FoundAt != -1)
                {
                        RichEdit1->SelStart = FoundAt;
                        RichEdit1->SelLength = comment_line.Length();
                        RichEdit1->SelAttributes->Color = clBlue;

                        RichEdit1->SelLength = 0;
                }
        }

        RichEdit1->SelStart = 0;
        RichEdit1->Visible = true;
        if(k == 1) RichEdit1->SetFocus();
}
//---------------------------------------------------------------------------
void Read_Output_Mode (String keyword, String* InData)
{
    int     LineNumber;
    String  line, message;

    // find a line starting with keyword

    LineNumber = Find_Line(keyword);

    if(LineNumber)
    {
        line = Trim((InputData[AI]->RichEdit1->Lines->Strings[LineNumber-1]));
        *InData = Trim(line.Delete(1, keyword.Length()));

        if(keyword == "TITLE") return;

        if(keyword != "INTERVAL ADJUSTABLE" && (*InData).LowerCase() != "on" && (*InData).LowerCase() != "off")
            throw Exception(": Keyword: " + keyword.UpperCase()
                 +" must be followed by ON of OFF");
    }
    else
    {
        if(keyword == "TITLE") *InData = InputData[AI]->Caption;
        else *InData = "off";
    }

}
//---------------------------------------------------------------------------
int Read_Focus_Data (String keyword, String InDataS[])
{
    int     i, pos_comment, LineNumber, SubNum, ValidData = 1, error = 0;
    String  line, DataString, message;

    for(i=1; i <= 250; ++i) InDataS[i] = "0.0";

    // find a line starting with keyword

    LineNumber = Find_Line(keyword);

    if(LineNumber)
    {
        line = Trim((InputData[AI]->RichEdit1->Lines->Strings[LineNumber-1]));
        pos_comment = line.Pos("//");

        if(pos_comment)
        line.Delete(pos_comment, line.Length());

        DataString = Trim(line.Delete(1, keyword.Length()+1).UpperCase());

        SubNum = Set_Substrings(DataString, InDataS);

        if(SubNum > 0)
        for(i=1; i <= SubNum; ++i)
            if( !Check_Valid_Data (InDataS[i]) )
            {
//                InputData[AI]->Error_Line = InDataS[i];

//                Highlight_Error_Line(InputData[AI]->RichEdit1, 1);

                ValidData = 0;
                break;
            }

        error =   SubNum == 0 || ValidData == 0
               || (SubNum > 1 && (keyword != "IMAGE PLANE" && keyword != "ASYMPTOTIC IMAGE PLANE"));

        if(error)
        {
            if(keyword == "NUMBER OF INTERVALS")
                throw Exception(": Keyword: NUMBER OF INTERVALS must be followed by an even number");
            else
                throw Exception(": Keyword: "+ keyword.UpperCase()
                 +" must be followed by a real value");
        }

        if(keyword == "REAL APERTURE PLANE")         InputData[AI]->focus.nap = 1;
        else if(keyword == "VIRTUAL APERTURE PLANE") InputData[AI]->focus.nap = 2;
    }

    if(LineNumber) return SubNum;
    else           return 0;
//    else           return 1;
}
//---------------------------------------------------------------------------
int Set_Substrings (String DataString, String InDataS[])
{
    int i, n_count, SubNum = 0;
    String line;

    if(DataString.Length() == 0) return SubNum;

    //  set the substrings

    line = DataString;
    while(line.Length() > 0)
    {
     n_count = 0;
     for(i=1; i <= line.Length(); ++i)
     {
      ++n_count;
      if( (i > 1 && (line[i] == ' ' || line[i] == '\t') && DataString[i-1] != ' ') || i == line.Length())
      {
       InDataS[++SubNum] = Trim( line.SubString(1, n_count) );
       break;
      }
     }

     line = DataString.Delete(1, n_count);
    }

    return SubNum;
}
//---------------------------------------------------------------------------
int Check_Valid_Data (String InDataS)
{
    int k, error = 0, num_E=0, num_dot=0;

    InDataS = InDataS.UpperCase();

    if( InDataS.Length() == 0) error = 1;

    for(k=0; k < InDataS.Length(); ++k)
        if( isalpha(InDataS.c_str()[k]) && InDataS.c_str()[k] != 'E' )
            error = 1;

    if(error == 0)
        for(k=0; k < InDataS.Length(); ++k)
            if( InDataS.c_str()[k] == 'E' )
            {
                ++num_E;
                if( k == 0 ) error = 1;
                if( !isdigit(InDataS.c_str()[k-1])
                    && InDataS.c_str()[k-1] != '.' ) error = 1;
                if( !isdigit(InDataS.c_str()[k+1])
                    && InDataS.c_str()[k+1] != '-'
                    && InDataS.c_str()[k+1] != '+')  error = 1;
            }
    if(num_E > 1) error = 1;

    if(error == 0)
        for(k=0; k < InDataS.Length(); ++k)
            if( InDataS.c_str()[k] == '-' )
            {
                if( k != 0 && InDataS.c_str()[k-1] != 'E' ) error = 1;
                if( !isdigit(InDataS.c_str()[k+1])
                && InDataS.c_str()[k+1] != '.')  error = 1;
            }

    if(error == 0)
        for(k=0; k < InDataS.Length(); ++k)
            if( InDataS.c_str()[k] == '.')
            {
                ++num_dot;

                if(k > 0 && k < InDataS.Length()-1 )
                {
                  if( !isspace(InDataS.c_str()[k-1])
                    && !isdigit(InDataS.c_str()[k-1])
                    && InDataS.c_str()[k-1] != '-' ) error = 1;
                  if( !isdigit(InDataS.c_str()[k+1])
                    && InDataS.c_str()[k+1] != 'E')  error = 1;
                }
            }
    if(num_dot > 1) error = 1;

    if(error == 0)
        if( InDataS.Pos(",") ) error = 1;

    if(error == 0) return 1;
    else
    {
        if(InputData[AI]->pot_file != NULL || InputData[AI]->ErrorLineHighlight == 0) return 0;
        
        if(InputData[AI]->Active == true && InputData[AI]->RichEdit1->ReadOnly == false && InDataS != "V")
        {
          InputData[AI]->Error_Line = InDataS;

          Highlight_Error_Line(InputData[AI]->RichEdit1, 1);
        }

        return 0;
    }
}
//---------------------------------------------------------------------------
void Check_Focus_Data ()
{

    if ( (InputData[AI]->column.nj-1) % 2 )
        throw Exception(": Keyword: NUMBER OF INTERVALS must be followed by an even number");

    if(InputData[AI]->focus.mcr > 0 && InputData[AI]->focus.zoa >= InputData[AI]->focus.zia)
        throw Exception(": Object and Image Planes are incorrectly defined (Zi <= Zo)");

//    if(InputData[AI]->focus.alpha + InputData[AI]->focus.alpha_o + InputData[AI]->focus.ap_dia <= 0.0)
//        throw Exception(": Aperture Angle must be specified as a positive value");

    if(InputData[AI]->focus.fb + InputData[AI]->focus.fb_o < 0.)
        throw Exception(": Shaped Beam must be specified as a positive value");

    if(InputData[AI]->focus.source_size < 0.0)
        throw Exception(": Source Size must be specified as a positive value");

    if(InputData[AI]->focus.fm < 0.)
        throw Exception(": Main Field must be specified as a positive value");

    if(InputData[AI]->focus.fs < 0.)
        throw Exception(": Sub Field must be specified as a positive value");

    if(InputData[AI]->focus.ft < 0.)
        throw Exception(": Tertiary Field must be specified as a positive value");

    if(InputData[AI]->focus.nap == 1)
    {
        if(InputData[AI]->focus.mcr > 0 && (InputData[AI]->focus.zap < InputData[AI]->focus.zoa || InputData[AI]->focus.zap > InputData[AI]->focus.zia))
            throw Exception(": Real aperture must be specified between object and image planes");
        else if(InputData[AI]->focus.mcr == 0 && InputData[AI]->focus.zap < InputData[AI]->focus.zoa)
            throw Exception(": Real aperture must be specified after object plane");
    }
}
//---------------------------------------------------------------------------
int Get_Element_Number(String keyword, String InDataS[])
{
    int    i, j, j_end;
    String line;

    for(i=1; i <= 250; ++i) InDataS[i] = "0.0";

    // find a line starting with keyword

    int LineNumber = Find_Line(keyword);

    if(LineNumber)
    {
        i = 0;  //  initialize the number of electrostatic lenses

        j_end =  InputData[AI]->RichEdit1->Lines->Count;
        for(j=LineNumber; j <= j_end; ++j)
        {
            line = Trim((InputData[AI]->RichEdit1->Lines->
                    Strings[j]).UpperCase());

            // skip blank and comment lines

            if(line.Length() == 0 || line.Pos("//") == 1) continue;

            if(Find_Valid_Aber_Keyword(line) || j == j_end) break;

            //  increment of i and set InDataS

            InDataS[++i] = line;

        }

        return i;
    }
    else return 0;
}
//---------------------------------------------------------------------------
void Set_Magnetic_Lens_Links()
{
    int    i, i_master, j;
    double mr;
    String mlink_name;

    for(i=1; i <= InputData[AI]->column.nleb; ++i)
    {
        if( InputData[AI]->mlens[i].Get_ntlb() > 0 )
        {
            i_master = i;

            for(j=i-1; j >= 1; --j)
                if( InputData[AI]->mlens[i].Get_ntlb() == InputData[AI]->mlens[j].Get_ntlb() )
                    i_master = j;

            if(i_master == i)
            {
                mlink_name = "mag_master" + IntToStr(InputData[AI]->mlens[i].Get_ntlb());

                InputData[AI]->mlens[i].Set_mlink( mlink_name );
            }
            else
            {
                if(InputData[AI]->mlens[i_master].Get_amlb() == 0.0)
                    throw Exception(": The relative strength of Master magnetic lens " +IntToStr(i_master) + " must be non-zero");
                else
                {
                    InputData[AI]->mlens[i].Set_mlink( InputData[AI]->mlens[i_master].Get_mlink() );
                    mr = InputData[AI]->mlens[i].Get_amlb() / InputData[AI]->mlens[i_master].Get_amlb();
                    InputData[AI]->mlens[i].Set_mratio(mr);
                }
            }
        }
        else
        {
            mlink_name = "mag_ind" + IntToStr(InputData[AI]->mlens[i].Get_ntlb());
            InputData[AI]->mlens[i].Set_mlink(mlink_name);
        }
    }
}
//---------------------------------------------------------------------------
void Open_Aber_Output_Files()
{
    int dot_pos = InputData[AI]->Caption.Pos('.');


    InputData[AI]->OutputResName = InputData[AI]->Caption.Delete(dot_pos+1, 3) + "res";

    InputData[AI]->OutputIcsName = InputData[AI]->Caption.Delete(dot_pos+1, 3) + "ics";

    InputData[AI]->OutputSpoName = InputData[AI]->Caption.Delete(dot_pos+1, 3) + "spo";

    InputData[AI]->res_file = fopen(InputData[AI]->OutputResName.c_str(), "w");

    InputData[AI]->ListBox1->Items->Add("Creating Output File: " + InputData[AI]->OutputResName);
    InputData[AI]->ListBox1->Update();
}
//---------------------------------------------------------------------------
void Write_Out_Aber_Input_Data()
{
    int i;
    double  zo_real, zi_real;
    String filename, title;

    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '=');

    fprintf(InputData[AI]->res_file, "\n\n\n%47s\n\n\n", "DATA AND RESULTS FILES");

    fprintf(InputData[AI]->res_file, "INPUT FILES:\n");

    filename = ExtractFileName(InputData[AI]->Caption);
    fprintf(InputData[AI]->res_file, "%51s%15s\n",
	    "Focusing Conditions...............", filename.c_str());

    for(i=1; i <= InputData[AI]->column.nleb; ++i)
    {
        filename = InputData[AI]->mlens[i].Get_FileName();
        if(i == 1) fprintf(InputData[AI]->res_file, "%51s%15s\n",
                   "Magnetic lens(es).................", filename.c_str());
        else       fprintf(InputData[AI]->res_file, "%51s%15s\n",
                   "                                  ", filename.c_str());
    }

    for(i=1; i <= InputData[AI]->column.nlev; ++i)
    {
        filename = InputData[AI]->elens[i].Get_FileName();
        if(i == 1) fprintf(InputData[AI]->res_file, "%51s%15s\n",
                   "Electrostatic lens(es)............", filename.c_str());
        else       fprintf(InputData[AI]->res_file, "%51s%15s\n",
                   "                                  ", filename.c_str());
    }

    for(i=1; i <= InputData[AI]->column.ndem; ++i)
    {
        filename = InputData[AI]->maindef[i].Get_FileName();
        if(i == 1) fprintf(InputData[AI]->res_file, "%51s%15s\n",
                   "Main-field deflector(s)...........", filename.c_str());
        else       fprintf(InputData[AI]->res_file, "%51s%15s\n",
                   "                                  ", filename.c_str());
    }

    for(i=1; i <= InputData[AI]->column.ndes; ++i)
    {
        filename = InputData[AI]->subdef[i].Get_FileName();
        if(i == 1) fprintf(InputData[AI]->res_file, "%51s%15s\n",
                   "Sub-field deflector(s)............", filename.c_str());
        else       fprintf(InputData[AI]->res_file, "%51s%15s\n",
                   "                                  ", filename.c_str());
    }

    for(i=1; i <= InputData[AI]->column.ndet; ++i)
    {
        filename = InputData[AI]->tertdef[i].Get_FileName();
        if(i == 1) fprintf(InputData[AI]->res_file, "%51s%15s\n",
                   "Tertiary-field deflector(s).......", filename.c_str());
        else       fprintf(InputData[AI]->res_file, "%51s%15s\n",
                   "                                  ", filename.c_str());
    }

    fprintf(InputData[AI]->res_file, "OUTPUT FILES:\n");

    filename = ExtractFileName(InputData[AI]->OutputResName);
    fprintf(InputData[AI]->res_file, "%51s%15s\n",
            "Optical Properties................", filename.c_str());

    fprintf(InputData[AI]->res_file, "\n\n");
    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '=');

    fprintf(InputData[AI]->res_file, "\n\n\n%38s\n\n\n", "TITLES");

    fputs (InputData[AI]->focus.title.c_str(), InputData[AI]->res_file);
    fprintf(InputData[AI]->res_file, " \n");

    for(i=1; i <= InputData[AI]->column.nleb; ++i)
    {
        title = InputData[AI]->mlens[i].Get_Title();
        fprintf(InputData[AI]->res_file, "%s\n", title.c_str());
    }

    for(i=1; i <= InputData[AI]->column.nlev; ++i)
    {
        title = InputData[AI]->elens[i].Get_Title();
        fprintf(InputData[AI]->res_file, "%s\n", title.c_str());
    }

    for(i=1; i <= InputData[AI]->column.ndem; ++i)
    {
        title = InputData[AI]->maindef[i].Get_Title();
        fprintf(InputData[AI]->res_file, "%s\n", title.c_str());
    }

    for(i=1; i <= InputData[AI]->column.ndes; ++i)
    {
        title = InputData[AI]->subdef[i].Get_Title();
        fprintf(InputData[AI]->res_file, "%s\n", title.c_str());
    }

    for(i=1; i <= InputData[AI]->column.ndet; ++i)
    {
        title = InputData[AI]->tertdef[i].Get_Title();
        fprintf(InputData[AI]->res_file, "%s\n", title.c_str());
    }



    fprintf(InputData[AI]->res_file, "\n\n");
    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '=');
    fprintf(InputData[AI]->res_file, "\n\n\n");

    fprintf(InputData[AI]->res_file, "%45s\n\n\n\n", "INPUT DATA VALUES");

    fprintf(InputData[AI]->res_file, " IMAGING CONDITIONS DATA:\n\n\n");

    if ( InputData[AI]->type.nasymp_ob == 0)
    fprintf(InputData[AI]->res_file,
         "%56s %11.4f\n",
         "OBJECT PLANE .......................... Zo(mm)   =",
         InputData[AI]->focus.zoa*1.0e3);
    else
    fprintf(InputData[AI]->res_file,
         "%56s %11.4lf\n",
         "ASYMPTTIC OBJECT PLANE ................ Zo(mm)   =",
         1.e3*InputData[AI]->focus.zoa);

    for(i=1; i <= InputData[AI]->focus.mcr-1; ++ i)
    {
        fprintf(InputData[AI]->res_file,
            "\n%31s%2d ........... Zim(mm)  = %11.4f",
            "INTERMEDIATE IMAGE PLANE-", i,InputData[AI]->focus.zcr[i]*1.0e3);
    }

    if ( InputData[AI]->type.nasymp_im == 0)
    {
        if(InputData[AI]->focus.mcr > 1)
        fprintf(InputData[AI]->res_file,
            "\n%56s %11.4f\n\n",
            "FINAL IMAGE PLANE ..................... Zi(mm)   =",
            InputData[AI]->focus.zia*1.0e3);
        else
        fprintf(InputData[AI]->res_file,
            "%56s %11.4f\n",
            "IMAGE PLANE ........................... Zi(mm)   =",
            InputData[AI]->focus.zia*1.0e3);
    }
    else
    {
        if(InputData[AI]->focus.mcr > 1)
        fprintf(InputData[AI]->res_file,
            "\n%56s %11.4f\n\n",
            "FINAL ASYMPTOTIC IMAGE PLANE .......... Zi(mm)   =",
            InputData[AI]->focus.zia*1.0e3);
        else
        fprintf(InputData[AI]->res_file,
            "%56s %11.4f\n",
            "ASYMPTOTIC IMAGE PLANE ................ Zi(mm)   =",
            InputData[AI]->focus.zia*1.0e3);
    }

    //  if nap is not equal to zero, write out the position
    //  of the illumination aperture plane

    if(InputData[AI]->focus.nap == 1)
    {
        fprintf(InputData[AI]->res_file,
            "%56s %11.4f\n",
            "REAL APERTURE POSITION ................ Zap(mm)  =",
            InputData[AI]->focus.zap*1.0e3);

        if(InputData[AI]->focus.ap_dia > 0.)
            fprintf(InputData[AI]->res_file,
                "%56s %11.4f\n",
                "REAL APERTURE DIAMETER ................ Dap(mm)  =",
                InputData[AI]->focus.ap_dia*1.0e3);
    }
    else if(InputData[AI]->focus.nap == 2)
        fprintf(InputData[AI]->res_file,
            "%56s %11.4f\n",
            "VIRTUAL APERTURE PLANE ................ Zap(mm)  =",
            InputData[AI]->focus.zap*1.0e3);

    fprintf(InputData[AI]->res_file, "\n");

    fprintf(InputData[AI]->res_file,
        "%56s %11.4f\n",
        "APERTURE ANGLE AT IMAGE PLANE ......... Ai(mrad) =",
        InputData[AI]->focus.alpha*1.0e3);
    fprintf(InputData[AI]->res_file,
        "%56s %11.4f\n",
        "APERTURE ANGLE AT OBJECT PLANE ........ Ao(mrad) =",
        InputData[AI]->focus.alpha_o*1.0e3);

    if(InputData[AI]->focus.source_size > 0.0)
        fprintf(InputData[AI]->res_file,
            "%56s %11.4f\n",
            "SOURCE SIZE ........................ So(microns) =",
            InputData[AI]->focus.source_size*1.0e6);

    if(InputData[AI]->focus.fb + InputData[AI]->focus.fb_o > 0.0)
    {
        fprintf(InputData[AI]->res_file,
            "%56s %11.4f\n",
            "BEAM SIZE AT IMAGE PLANE ............... Bi (mm) =",
            InputData[AI]->focus.fb*1.0e3);
        fprintf(InputData[AI]->res_file,
            "%56s %11.4f\n",
            "BEAM SIZE AT OBJECT PLANE .............. Bo (mm) =",
            InputData[AI]->focus.fb_o*1.0e3);
    }

    if(InputData[AI]->focus.fm > 0.0)
        fprintf(InputData[AI]->res_file,
            "%56s %11.4f\n",
            "FIELD SIZE FOR MAIN DEFLECTION .......... M (mm) =",
            InputData[AI]->focus.fm*1.0e3);

    if(InputData[AI]->focus.fs > 0.0)
        fprintf(InputData[AI]->res_file,
            "%56s %11.4f\n",
            "FIELD SIZE FOR SUB  DEFLECTION .......... S (mm) =",
            InputData[AI]->focus.fs*1.0e3);

    if(InputData[AI]->focus.ft > 0.0)
        fprintf(InputData[AI]->res_file,
            "%56s %11.4f\n\n",
            "FIELD SIZE FOR TERTIARY DEFLECTION ...... T (mm) =",
            InputData[AI]->focus.ft*1.0e3);

    InputData[AI]->focus.vi = InputData[AI]->lfield.va[InputData[AI]->column.nj];
    fprintf(InputData[AI]->res_file,
        "\n%56s %11.4f\n",
        "BEAM VOLTAGE AT IMAGE PLANE ........... V(Volts) =",
        InputData[AI]->focus.vi);

    fprintf(InputData[AI]->res_file,
        "%56s %11.4f\n",
        "BEAM VOLTAGE RIPPLE (PEAK-PEAK) ...... DV(Volts) =",
        InputData[AI]->focus.dv);


    // write cathode B and R on res_file

    if ( InputData[AI]->focus.slope_br != 0.0 || InputData[AI]->focus.slope_bc != 0.0)
    {
        fprintf( InputData[AI]->res_file, "\n\n");
        fprintf( InputData[AI]->res_file,
        "      RADIAL SLOPE OF WB AT OBJECT                     = %14.8f\n",
        InputData[AI]->focus.slope_br);
        fprintf( InputData[AI]->res_file,
        "      CIRCUM SLOPE OF WB AT OBJECT                     = %14.8f\n",
        InputData[AI]->focus.slope_bc);
        fprintf( InputData[AI]->res_file, "\n\n");
    }



    if ( InputData[AI]->focus.bc != 0.0 || InputData[AI]->focus.rco != 0.0)
    {
        fprintf( InputData[AI]->res_file, "\n\n");
        fprintf( InputData[AI]->res_file,
        "      MANETIC FLUX DENSITY AT CATHODE         (Teslas) = %12.6f\n",
        InputData[AI]->focus.bc);
        fprintf( InputData[AI]->res_file,
        "      RADIUS AT CATHODE/RADIUS AT OBJECT               = %12.6f\n",
        InputData[AI]->focus.rco);
        fprintf( InputData[AI]->res_file, "\n\n");
    }

    // write actual object or image for the asympotic case

    if ( InputData[AI]->type.nasymp_ob && InputData[AI]->region.za[1] < InputData[AI]->focus.zoa)
    {
        for (i = 1; i < InputData[AI]->column.nj; ++i)
        if ( InputData[AI]->rays.ra[i]*InputData[AI]->rays.ra[i+1] <= 0.0 )
        {
                zo_real = Set_Z_Where_Ra_Equal_To_Zero( i, InputData[AI]->rays.ra);
                break;
        }

        fprintf( InputData[AI]->res_file,
             "\n%56s %11.4lf\n",
             "REAL OBJECT PLANE...................... Zo(mm)   =",
             1.e3*zo_real);
    }

    if ( InputData[AI]->type.nasymp_im && InputData[AI]->region.zb[InputData[AI]->region.num] > InputData[AI]->focus.zia)
    {
        for (i = InputData[AI]->column.nj-1; i >= 1; --i)
        if ( InputData[AI]->rays.ra[i]*InputData[AI]->rays.ra[i+1] <= 0.0 )
        {
                zi_real = Set_Z_Where_Ra_Equal_To_Zero( i, InputData[AI]->rays.ra);
                break;
        }

        fprintf( InputData[AI]->res_file,
             "\n%56s %11.4lf\n",
             "REAL IMAGE PLANE ...................... Zi(mm)   =",
             1.e3*zi_real);
  }


    //  write out the lenses and deflectors parameters

    fprintf(InputData[AI]->res_file, "\n\n\n OPTICAL ELEMENTS DATA:\n\n");
    fprintf(InputData[AI]->res_file, "%75s\n","   AXIAL    RELATIVE  SIZE SCALE    ROTATION");
    fprintf(InputData[AI]->res_file, "%75s\n","POSITION    STRENGTH      FACTOR       ANGLE");
    fprintf(InputData[AI]->res_file, "%75s\n","    (mm)                           (degrees)");

    if(InputData[AI]->column.nleb > 0)
    {
        for(i=1; i <= InputData[AI]->column.nleb; ++i)
            fprintf(InputData[AI]->res_file, "\n%22s%2d   %12.4f%12.4f%12.4f       -",
            "MAGNETIC    LENS",
            i, InputData[AI]->mlens[i].Get_zlb()*1.0e3,
               InputData[AI]->mlens[i].Get_amlb_ini(),
               InputData[AI]->mlens[i].Get_scalb());
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(InputData[AI]->column.nlev > 0)
    {
        for(i=1; i <= InputData[AI]->column.nlev; ++i)
            fprintf(InputData[AI]->res_file, "\n%22s%2d   %12.4f       -    %12.4f       -",
            "ELECTRIC    LENS",
            i, InputData[AI]->elens[i].Get_zlv()*1.0e3,
               InputData[AI]->elens[i].Get_scalv());
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(InputData[AI]->column.ndem > 0)
    {
        for(i=1; i <= InputData[AI]->column.ndem; ++i)
            if(InputData[AI]->type.nmain == "magdef")
                fprintf(InputData[AI]->res_file, "\n%22s%2d   %12.4f%12.4f%12.4f%12.4f",
                "MAG   MAIN  DEFL",
                i, InputData[AI]->maindef[i].Get_zdef()*1.0e3,
                   InputData[AI]->maindef[i].Get_rsdef(),
                   InputData[AI]->maindef[i].Get_scadef(),
                   InputData[AI]->maindef[i].Get_radef());
            else
                fprintf(InputData[AI]->res_file, "\n%22s%2d   %12.4f%12.4f%12.4f%12.4f",
                "ELEC  MAIN  DEFL",
                i, InputData[AI]->maindef[i].Get_zdef()*1.0e3,
                   InputData[AI]->maindef[i].Get_rsdef(),
                   InputData[AI]->maindef[i].Get_scadef(),
                   InputData[AI]->maindef[i].Get_radef());
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(InputData[AI]->column.ndes > 0)
    {
        for(i=1; i <= InputData[AI]->column.ndes; ++i)
            if(InputData[AI]->type.nsub == "magdef")
                fprintf(InputData[AI]->res_file, "\n%22s%2d   %12.4f%12.4f%12.4f%12.4f",
                "MAG   SUB   DEFL",
                i, InputData[AI]->subdef[i].Get_zdef()*1.0e3,
                   InputData[AI]->subdef[i].Get_rsdef(),
                   InputData[AI]->subdef[i].Get_scadef(),
                   InputData[AI]->subdef[i].Get_radef());
            else
                fprintf(InputData[AI]->res_file, "\n%22s%2d   %12.4f%12.4f%12.4f%12.4f",
                "ELEC  SUB   DEFL",
                i, InputData[AI]->subdef[i].Get_zdef()*1.0e3,
                   InputData[AI]->subdef[i].Get_rsdef(),
                   InputData[AI]->subdef[i].Get_scadef(),
                   InputData[AI]->subdef[i].Get_radef());
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(InputData[AI]->column.ndet > 0)
    {
        for(i=1; i <= InputData[AI]->column.ndet; ++i)
            if(InputData[AI]->type.ntert == "magdef")
                fprintf(InputData[AI]->res_file, "\n%22s%2d   %12.4f%12.4f%12.4f%12.4f",
                "MAG   TERT  DEFL",
                i, InputData[AI]->tertdef[i].Get_zdef()*1.0e3,
                   InputData[AI]->tertdef[i].Get_rsdef(),
                   InputData[AI]->tertdef[i].Get_scadef(),
                   InputData[AI]->tertdef[i].Get_radef());
            else
                fprintf(InputData[AI]->res_file, "\n%22s%2d   %12.4f%12.4f%12.4f%12.4f",
                "ELEC  TERT  DEFL",
                i, InputData[AI]->tertdef[i].Get_zdef()*1.0e3,
                   InputData[AI]->tertdef[i].Get_rsdef(),
                   InputData[AI]->tertdef[i].Get_scadef(),
                   InputData[AI]->tertdef[i].Get_radef());
        fprintf(InputData[AI]->res_file, "\n");
    }
}
//---------------------------------------------------------------------------
void Write_Out_1st_Order_Properties()
{
    int i, n;
    double pid;

    fprintf(InputData[AI]->res_file, "\n\n");

    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '=');
    fprintf(InputData[AI]->res_file, "\n\n\n");

    fprintf(InputData[AI]->res_file, "%70s\n\n\n\n",
        "FIELD AND DRIFT REGIONS AND NUMBER OF INTERVALS FOR COMPUTATION");

    fprintf(InputData[AI]->res_file, " TOTAL NUMBER OF INTERVALS FOR COMPUTATION             = %11d\n\n", InputData[AI]->column.nj-1);

    fprintf(InputData[AI]->res_file, "  FIELD REGIONS:\n");

    for(n=1; n <= InputData[AI]->region.num; ++n)
        fprintf(InputData[AI]->res_file, "   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS = %11d\n",
            n, InputData[AI]->region.za[n]*1.0e3, InputData[AI]->region.zb[n]*1.0e3, InputData[AI]->region.interval[n]);

    if(InputData[AI]->region.num > 1) fprintf(InputData[AI]->res_file, "\n  DRIFT REGIONS:\n");

    for(n=1; n <= InputData[AI]->region.num-1; ++n)
        if(InputData[AI]->aux.ap_test[n] + InputData[AI]->aux.zc_test[n] == 0)
            fprintf(InputData[AI]->res_file, "   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS =           2\n",
                n, InputData[AI]->region.zb[n]*1.0e3, InputData[AI]->region.za[n+1]*1.0e3);
        else if(InputData[AI]->aux.ap_test[n] + InputData[AI]->aux.zc_test[n] == 1)
            fprintf(InputData[AI]->res_file, "   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS =           4\n",
                n, InputData[AI]->region.zb[n]*1.0e3, InputData[AI]->region.za[n+1]*1.0e3);
        else if(InputData[AI]->aux.ap_test[n] * InputData[AI]->aux.zc_test[n] == 1)
            fprintf(InputData[AI]->res_file, "   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS =           6\n",
                n, InputData[AI]->region.zb[n]*1.0e3, InputData[AI]->region.za[n+1]*1.0e3);

    fprintf(InputData[AI]->res_file, "\n\n\n");

    //  write out the first-order properties

    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '=');

    fprintf(InputData[AI]->res_file, "\n\n\n%47s\n\n\n%21s\n\n",
        "FIRST-ORDER PROPERTIES", "FOCUSING PROPERTIES:");

    //  write out the lens exciations and voltages

    if(InputData[AI]->column.nleb > 0)
    {
        for(i=1; i <= InputData[AI]->column.nleb; ++i)
            fprintf(InputData[AI]->res_file, "%23s%2d%33s%12.4f\n",
            "MAGNETIC LENS No.",i,"EXCITATION  (Ampturns)   =",
            InputData[AI]->mlens[i].Get_amlb()*InputData[AI]->mlens[i].Get_ex());
        fprintf(InputData[AI]->res_file, "\n\n\n");
    }

    if(InputData[AI]->column.nlev > 0)
    {
        for(i=1; i <= InputData[AI]->column.nlev; ++i)
        {
            fprintf(InputData[AI]->res_file, "%28s%2d%28s%12.4f\n",
                "ELECTROSTATIC LENS No.",i,"ELECTRODE-1    (Volts)   =",
                InputData[AI]->elens[i].Get_vele(1));

            if( InputData[AI]->elens[i].Get_nelec() > 1)
                for(n=2; n <= InputData[AI]->elens[i].Get_nelec(); ++n)
                    fprintf(InputData[AI]->res_file, "%42s%1d%15s%12.4f\n",
                        "ELECTRODE-",n,"(Volts)   =", InputData[AI]->elens[i].Get_vele(n));
        }
        fprintf(InputData[AI]->res_file, "\n\n\n");
    }

    fprintf(InputData[AI]->res_file, "%58s%12.4f\n",
        "ANGULAR MAGNIFICATION ..........................   =",
        sqrt(InputData[AI]->aux.v_object/InputData[AI]->aux.v_image)/InputData[AI]->parpro.mag);

    if(InputData[AI]->focus.mcr > 1)
        for(i=1; i <= InputData[AI]->focus.mcr; ++i)
            fprintf(InputData[AI]->res_file,
                "      SECTION %2d MAGNIFICATION .......................   =%12.4f\n",
                i, InputData[AI]->parpro.mag_section[i]);

    pid = atan(1.0)/45.0;

    fprintf(InputData[AI]->res_file, "%58s%12.4f\n%58s%12.4f\n",
        "MAGNIFICATION ..................................   =", InputData[AI]->parpro.mag,
        "ROTATION ANGLE ....................    (degrees)   =", InputData[AI]->parpro.thi/pid);
    fprintf(InputData[AI]->res_file, "\n\n\n");

    //  write out paraxial deflection sensitivities

    if(InputData[AI]->column.ndem + InputData[AI]->column.ndes + InputData[AI]->column.ndet > 0)
    {
        fprintf(InputData[AI]->res_file, " DEFLECTION SENSITIVITIES:\n\n");

        if(InputData[AI]->type.nmain == "magdef")
            fprintf(InputData[AI]->res_file, "%58s%12.4f\n\n",
            "MAIN FIELD ........................    (mm/Amp )   =",
            InputData[AI]->parpro.dsm*1.0e3);
        else if(InputData[AI]->type.nmain == "eledef")
            fprintf(InputData[AI]->res_file, "%58s%12.4f\n\n",
            "MAIN FIELD ........................    (mm/Volt)   =",
            InputData[AI]->parpro.dsm*1.0e3);

        if(InputData[AI]->type.nsub == "magdef")
            fprintf(InputData[AI]->res_file, "%58s%12.4f\n\n",
            "SUB  FIELD ........................    (mm/Amp )   =",
            InputData[AI]->parpro.dss*1.0e3);
        else if(InputData[AI]->type.nsub == "eledef")
            fprintf(InputData[AI]->res_file, "%58s%12.4f\n\n",
            "SUB FIELD .........................    (mm/Volt)   =",
            InputData[AI]->parpro.dss*1.0e3);

        if(InputData[AI]->type.ntert == "magdef")
            fprintf(InputData[AI]->res_file, "%58s%12.4f\n\n",
            "TERTIARY FIELD ....................    (mm/Amp )   =",
            InputData[AI]->parpro.dst*1.0e3);
        else if(InputData[AI]->type.ntert == "eledef")
            fprintf(InputData[AI]->res_file, "%58s%12.4f\n\n",
            "TERTIARY FIELD ....................    (mm/Volt)   =",
            InputData[AI]->parpro.dst*1.0e3);

        fprintf(InputData[AI]->res_file, " DEFLECTION DIRECTIONS:\n\n");

        if(InputData[AI]->column.ndem > 0)
            fprintf(InputData[AI]->res_file, "%58s%12.4f\n\n",
            "MAIN FIELD ...........................    (Deg.)   =",
            InputData[AI]->parpro.psim/pid);

        if(InputData[AI]->column.ndes > 0)
            fprintf(InputData[AI]->res_file, "%58s%12.4f\n\n",
            "SUB FIELD ............................    (Deg.)   =",
            InputData[AI]->parpro.psis/pid);

        if(InputData[AI]->column.ndet > 0)
            fprintf(InputData[AI]->res_file, "%58s%12.4f\n\n",
            "TERTIARY FIELD .......................    (Deg.)   =",
            InputData[AI]->parpro.psit/pid);

        fprintf(InputData[AI]->res_file, "\n");
    }

    if(InputData[AI]->column.ndem + InputData[AI]->column.ndes + InputData[AI]->column.ndet > 0
        || InputData[AI]->focus.fb + InputData[AI]->focus.fb_o > 0)
    {
        fprintf(InputData[AI]->res_file," NORMALIZED LANDING SLOPES:\n\n");
        fprintf(InputData[AI]->res_file,"%70s\n\n",
        "  REAL     IMAGINARY");

        if(InputData[AI]->focus.fb + InputData[AI]->focus.fb_o > 0)
            fprintf(InputData[AI]->res_file, "%42s%14.4f%14.4f\n\n",
            "SHAPED BEAM ........................",
            real(InputData[AI]->parpro.wb_sli), imag(InputData[AI]->parpro.wb_sli));

        if(InputData[AI]->column.ndem > 0)
            fprintf(InputData[AI]->res_file, "%42s%14.4f%14.4f\n\n",
            "MAIN FIELD .........................",
            real(InputData[AI]->parpro.wm_sli), imag(InputData[AI]->parpro.wm_sli));

        if(InputData[AI]->column.ndes > 0)
            fprintf(InputData[AI]->res_file, "%42s%14.4f%14.4f\n\n",
            "SUB FIELD ..........................",
            real(InputData[AI]->parpro.ws_sli), imag(InputData[AI]->parpro.ws_sli));

        if(InputData[AI]->column.ndet > 0)
            fprintf(InputData[AI]->res_file, "%42s%14.4f%14.4f\n\n",
            "TERTIARY FIELD .....................",
            real(InputData[AI]->parpro.wt_sli), imag(InputData[AI]->parpro.wt_sli));

        fprintf(InputData[AI]->res_file, "\n");

        fprintf(InputData[AI]->res_file," LANDING ANGLES AT RIGHT-UP CORNER OF IMAGE PLANE:\n\n");
        fprintf(InputData[AI]->res_file,"%70s\n%70s\n\n\n",
        "RADIAL       CIRCUMF","(degrees)     (degrees)");

        if(InputData[AI]->focus.fb + InputData[AI]->focus.fb_o > 0)
            fprintf(InputData[AI]->res_file, "%42s%14.4f%14.4f\n\n",
            "SHAPED BEAM ........................",
            InputData[AI]->parpro.xb_landi/pid, InputData[AI]->parpro.yb_landi/pid);

        if(InputData[AI]->column.ndem > 0)
            fprintf(InputData[AI]->res_file, "%42s%14.4f%14.4f\n\n",
            "MAIN FIELD .........................",
            InputData[AI]->parpro.xm_landi/pid, InputData[AI]->parpro.ym_landi/pid);

        if(InputData[AI]->column.ndes > 0)
            fprintf(InputData[AI]->res_file, "%42s%14.4f%14.4f\n\n",
            "SUB FIELD ..........................",
            InputData[AI]->parpro.xs_landi/pid, InputData[AI]->parpro.ys_landi/pid);

        if(InputData[AI]->column.ndet > 0)
            fprintf(InputData[AI]->res_file, "%42s%14.4f%14.4f\n\n",
            "TERTIARY FIELD .....................",
            InputData[AI]->parpro.xt_landi/pid, InputData[AI]->parpro.yt_landi/pid);

        fprintf(InputData[AI]->res_file, "\n\n");
    }
}
//---------------------------------------------------------------------------
void Write_Out_Aber_Log_Data()
{
    int i, n;
    double  zo_real, zi_real;
    String filename, title;

    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->log_file, "%1c", '=');

    fprintf(InputData[AI]->log_file, "\n\n\n%47s\n\n\n", "DATA AND RESULTS FILES");

    fprintf(InputData[AI]->log_file, "INPUT FILES:\n");

    filename = ExtractFileName(InputData[AI]->Caption);
    fprintf(InputData[AI]->log_file, "%51s%15s\n",
	    "Focusing Conditions...............", filename.c_str());

    for(i=1; i <= InputData[AI]->column.nleb; ++i)
    {
        filename = InputData[AI]->mlens[i].Get_FileName();
        if(i == 1) fprintf(InputData[AI]->log_file, "%51s%15s\n",
                   "Magnetic lens(es).................", filename.c_str());
        else       fprintf(InputData[AI]->log_file, "%51s%15s\n",
                   "                                  ", filename.c_str());
    }

    for(i=1; i <= InputData[AI]->column.nlev; ++i)
    {
        filename = InputData[AI]->elens[i].Get_FileName();
        if(i == 1) fprintf(InputData[AI]->log_file, "%51s%15s\n",
                   "Electrostatic lens(es)............", filename.c_str());
        else       fprintf(InputData[AI]->log_file, "%51s%15s\n",
                   "                                  ", filename.c_str());
    }

    for(i=1; i <= InputData[AI]->column.ndem; ++i)
    {
        filename = InputData[AI]->maindef[i].Get_FileName();
        if(i == 1) fprintf(InputData[AI]->log_file, "%51s%15s\n",
                   "Main-field deflector(s)...........", filename.c_str());
        else       fprintf(InputData[AI]->log_file, "%51s%15s\n",
                   "                                  ", filename.c_str());
    }

    for(i=1; i <= InputData[AI]->column.ndes; ++i)
    {
        filename = InputData[AI]->subdef[i].Get_FileName();
        if(i == 1) fprintf(InputData[AI]->log_file, "%51s%15s\n",
                   "Sub-field deflector(s)............", filename.c_str());
        else       fprintf(InputData[AI]->log_file, "%51s%15s\n",
                   "                                  ", filename.c_str());
    }

    for(i=1; i <= InputData[AI]->column.ndet; ++i)
    {
        filename = InputData[AI]->tertdef[i].Get_FileName();
        if(i == 1) fprintf(InputData[AI]->log_file, "%51s%15s\n",
                   "Tertiary-field deflector(s).......", filename.c_str());
        else       fprintf(InputData[AI]->log_file, "%51s%15s\n",
                   "                                  ", filename.c_str());
    }

    fprintf(InputData[AI]->log_file, "OUTPUT FILES:\n");

    filename = ExtractFileName(InputData[AI]->OutputLogName);
    fprintf(InputData[AI]->log_file, "%51s%15s\n",
            "Optical Properties................", filename.c_str());

    fprintf(InputData[AI]->log_file, "\n\n");
    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->log_file, "%1c", '=');

    fprintf(InputData[AI]->log_file, "\n\n\n%38s\n\n\n", "TITLES");

    fputs (InputData[AI]->focus.title.c_str(), InputData[AI]->log_file);
    fprintf(InputData[AI]->log_file, " \n");

    for(i=1; i <= InputData[AI]->column.nleb; ++i)
    {
        title = InputData[AI]->mlens[i].Get_Title();
        fprintf(InputData[AI]->log_file, "%s\n", title.c_str());
    }

    for(i=1; i <= InputData[AI]->column.nlev; ++i)
    {
        title = InputData[AI]->elens[i].Get_Title();
        fprintf(InputData[AI]->log_file, "%s\n", title.c_str());
    }

    for(i=1; i <= InputData[AI]->column.ndem; ++i)
    {
        title = InputData[AI]->maindef[i].Get_Title();
        fprintf(InputData[AI]->log_file, "%s\n", title.c_str());
    }

    for(i=1; i <= InputData[AI]->column.ndes; ++i)
    {
        title = InputData[AI]->subdef[i].Get_Title();
        fprintf(InputData[AI]->log_file, "%s\n", title.c_str());
    }

    for(i=1; i <= InputData[AI]->column.ndet; ++i)
    {
        title = InputData[AI]->tertdef[i].Get_Title();
        fprintf(InputData[AI]->log_file, "%s\n", title.c_str());
    }



    fprintf(InputData[AI]->log_file, "\n\n");
    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->log_file, "%1c", '=');
    fprintf(InputData[AI]->log_file, "\n\n\n");

    fprintf(InputData[AI]->log_file, "%45s\n\n\n\n", "INPUT DATA VALUES");

    fprintf(InputData[AI]->log_file, " IMAGING CONDITIONS DATA:\n\n\n");

    if ( InputData[AI]->type.nasymp_ob == 0)
    fprintf(InputData[AI]->log_file,
         "%56s %11.4f\n",
         "OBJECT PLANE .......................... Zo(mm)   =",
         InputData[AI]->focus.zoa*1.0e3);
    else
    fprintf(InputData[AI]->log_file,
         "%56s %11.4lf\n",
         "ASYMPTTIC OBJECT PLANE ................ Zo(mm)   =",
         1.e3*InputData[AI]->focus.zoa);

    for(i=1; i <= InputData[AI]->focus.mcr-1; ++ i)
    {
        fprintf(InputData[AI]->log_file,
            "\n%31s%2d ........... Zim(mm)  = %11.4f",
            "INTERMEDIATE IMAGE PLANE-", i,InputData[AI]->focus.zcr[i]*1.0e3);
    }

    if ( InputData[AI]->type.nasymp_im == 0)
    {
        if(InputData[AI]->focus.mcr > 1)
        fprintf(InputData[AI]->log_file,
            "\n%56s %11.4f\n\n",
            "FINAL IMAGE PLANE ..................... Zi(mm)   =",
            InputData[AI]->focus.zia*1.0e3);
        else
        fprintf(InputData[AI]->log_file,
            "%56s %11.4f\n",
            "IMAGE PLANE ........................... Zi(mm)   =",
            InputData[AI]->focus.zia*1.0e3);
    }
    else
    {
        if(InputData[AI]->focus.mcr > 1)
        fprintf(InputData[AI]->log_file,
            "\n%56s %11.4f\n\n",
            "FINAL ASYMPTOTIC IMAGE PLANE .......... Zi(mm)   =",
            InputData[AI]->focus.zia*1.0e3);
        else
        fprintf(InputData[AI]->log_file,
            "%56s %11.4f\n",
            "ASYMPTOTIC IMAGE PLANE ................ Zi(mm)   =",
            InputData[AI]->focus.zia*1.0e3);
    }

    //  if nap is not equal to zero, write out the position
    //  of the illumination aperture plane

    if(InputData[AI]->focus.nap == 1)
    {
        fprintf(InputData[AI]->log_file,
            "%56s %11.4f\n",
            "REAL APERTURE POSITION ................ Zap(mm)  =",
            InputData[AI]->focus.zap*1.0e3);

        if(InputData[AI]->focus.ap_dia > 0.)
            fprintf(InputData[AI]->log_file,
                "%56s %11.4f\n",
                "REAL APERTURE DIAMETER ................ Dap(mm)  =",
                InputData[AI]->focus.ap_dia*1.0e3);
    }
    else if(InputData[AI]->focus.nap == 2)
        fprintf(InputData[AI]->log_file,
            "%56s %11.4f\n",
            "VIRTUAL APERTURE PLANE ................ Zap(mm)  =",
            InputData[AI]->focus.zap*1.0e3);

    fprintf(InputData[AI]->log_file, "\n");


    if(InputData[AI]->focus.alpha == 0.)
        InputData[AI]->focus.alpha = InputData[AI]->focus.alpha_o/fabs(InputData[AI]->parpro.mag)*sqrt(InputData[AI]->aux.v_object/InputData[AI]->aux.v_image);
    else
        InputData[AI]->focus.alpha_o = InputData[AI]->focus.alpha*fabs(InputData[AI]->parpro.mag)*sqrt(InputData[AI]->aux.v_image/InputData[AI]->aux.v_object);

    if(InputData[AI]->focus.fb == 0.)
        InputData[AI]->focus.fb  = InputData[AI]->focus.fb_o *fabs(InputData[AI]->parpro.mag);
    else
        InputData[AI]->focus.fb_o  = InputData[AI]->focus.fb /fabs(InputData[AI]->parpro.mag);

    fprintf(InputData[AI]->log_file,
        "%56s %11.4f\n",
        "APERTURE ANGLE AT IMAGE PLANE ......... Ai(mrad) =",
        InputData[AI]->focus.alpha*1.0e3);
    fprintf(InputData[AI]->log_file,
        "%56s %11.4f\n",
        "APERTURE ANGLE AT OBJECT PLANE ........ Ao(mrad) =",
        InputData[AI]->focus.alpha_o*1.0e3);

    if(InputData[AI]->focus.source_size > 0.0)
        fprintf(InputData[AI]->log_file,
            "%56s %11.4f\n",
            "SOURCE SIZE ........................ So(microns) =",
            InputData[AI]->focus.source_size*1.0e6);

    if(InputData[AI]->focus.fb + InputData[AI]->focus.fb_o > 0.0)
    {
        fprintf(InputData[AI]->log_file,
            "%56s %11.4f\n",
            "BEAM SIZE AT IMAGE PLANE ............... Bi (mm) =",
            InputData[AI]->focus.fb*1.0e3);
        fprintf(InputData[AI]->log_file,
            "%56s %11.4f\n",
            "BEAM SIZE AT OBJECT PLANE .............. Bo (mm) =",
            InputData[AI]->focus.fb_o*1.0e3);
    }

    if(InputData[AI]->focus.fm > 0.0)
        fprintf(InputData[AI]->log_file,
            "%56s %11.4f\n",
            "FIELD SIZE FOR MAIN DEFLECTION .......... M (mm) =",
            InputData[AI]->focus.fm*1.0e3);

    if(InputData[AI]->focus.fs > 0.0)
        fprintf(InputData[AI]->log_file,
            "%56s %11.4f\n",
            "FIELD SIZE FOR SUB  DEFLECTION .......... S (mm) =",
            InputData[AI]->focus.fs*1.0e3);

    if(InputData[AI]->focus.ft > 0.0)
        fprintf(InputData[AI]->log_file,
            "%56s %11.4f\n\n",
            "FIELD SIZE FOR TERTIARY DEFLECTION ...... T (mm) =",
            InputData[AI]->focus.ft*1.0e3);

    InputData[AI]->focus.vi = InputData[AI]->lfield.va[InputData[AI]->column.nj];
    fprintf(InputData[AI]->log_file,
        "\n%56s %11.4f\n",
        "BEAM VOLTAGE AT IMAGE PLANE ........... V(Volts) =",
        InputData[AI]->focus.vi);

    fprintf(InputData[AI]->log_file,
        "%56s %11.4f\n",
        "BEAM VOLTAGE RIPPLE (PEAK-PEAK) ...... DV(Volts) =",
        InputData[AI]->focus.dv);


    // write cathode B and R on log_file

    if ( InputData[AI]->focus.slope_br != 0.0 || InputData[AI]->focus.slope_bc != 0.0)
    {
        fprintf( InputData[AI]->log_file, "\n\n");
        fprintf( InputData[AI]->log_file,
        "      RADIAL SLOPE OF WB AT OBJECT                     = %14.8f\n",
        InputData[AI]->focus.slope_br);
        fprintf( InputData[AI]->log_file,
        "      CIRCUM SLOPE OF WB AT OBJECT                     = %14.8f\n",
        InputData[AI]->focus.slope_bc);
        fprintf( InputData[AI]->log_file, "\n\n");
    }



    if ( InputData[AI]->focus.bc != 0.0 || InputData[AI]->focus.rco != 0.0)
    {
        fprintf( InputData[AI]->log_file, "\n\n");
        fprintf( InputData[AI]->log_file,
        "      MANETIC FLUX DENSITY AT CATHODE         (Teslas) = %12.6f\n",
        InputData[AI]->focus.bc);
        fprintf( InputData[AI]->log_file,
        "      RADIUS AT CATHODE/RADIUS AT OBJECT               = %12.6f\n",
        InputData[AI]->focus.rco);
        fprintf( InputData[AI]->log_file, "\n\n");
    }

    // write actual object or image for the asympotic case

    if ( InputData[AI]->type.nasymp_ob && InputData[AI]->region.za[1] < InputData[AI]->focus.zoa)
    {
        for (i = 1; i < InputData[AI]->column.nj; ++i)
        if ( InputData[AI]->rays.ra[i]*InputData[AI]->rays.ra[i+1] <= 0.0 )
        {
                zo_real = Set_Z_Where_Ra_Equal_To_Zero( i, InputData[AI]->rays.ra);
                break;
        }

        fprintf( InputData[AI]->log_file,
             "\n%56s %11.4lf\n",
             "REAL OBJECT PLANE...................... Zo(mm)   =",
             1.e3*zo_real);
    }

    if ( InputData[AI]->type.nasymp_im && InputData[AI]->region.zb[InputData[AI]->region.num] > InputData[AI]->focus.zia)
    {
        for (i = InputData[AI]->column.nj-1; i >= 1; --i)
        if ( InputData[AI]->rays.ra[i]*InputData[AI]->rays.ra[i+1] <= 0.0 )
        {
                zi_real = Set_Z_Where_Ra_Equal_To_Zero( i, InputData[AI]->rays.ra);
                break;
        }

        fprintf( InputData[AI]->log_file,
             "\n%56s %11.4lf\n",
             "REAL IMAGE PLANE ...................... Zi(mm)   =",
             1.e3*zi_real);
  }


    fprintf(InputData[AI]->log_file, "\n\n\n");
    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->log_file, "%1c", '=');
    fprintf(InputData[AI]->log_file, "\n\n\n");

    fprintf(InputData[AI]->log_file, "%70s\n\n\n\n",
        "FIELD AND DRIFT REGIONS AND NUMBER OF INTERVALS FOR COMPUTATION");

    fprintf(InputData[AI]->log_file, " TOTAL NUMBER OF INTERVALS FOR COMPUTATION             = %11d\n\n", InputData[AI]->column.nj-1);

    fprintf(InputData[AI]->log_file, "  FIELD REGIONS:\n");

    for(n=1; n <= InputData[AI]->region.num; ++n)
        fprintf(InputData[AI]->log_file, "   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS = %11d\n",
            n, InputData[AI]->region.za[n]*1.0e3, InputData[AI]->region.zb[n]*1.0e3, InputData[AI]->region.interval[n]);

    if(InputData[AI]->region.num > 1) fprintf(InputData[AI]->log_file, "\n  DRIFT REGIONS:\n");

    for(n=1; n <= InputData[AI]->region.num-1; ++n)
        if(InputData[AI]->aux.ap_test[n] + InputData[AI]->aux.zc_test[n] == 0)
            fprintf(InputData[AI]->log_file, "   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS =           2\n",
                n, InputData[AI]->region.zb[n]*1.0e3, InputData[AI]->region.za[n+1]*1.0e3);
        else if(InputData[AI]->aux.ap_test[n] + InputData[AI]->aux.zc_test[n] == 1)
            fprintf(InputData[AI]->log_file, "   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS =           4\n",
                n, InputData[AI]->region.zb[n]*1.0e3, InputData[AI]->region.za[n+1]*1.0e3);
        else if(InputData[AI]->aux.ap_test[n] * InputData[AI]->aux.zc_test[n] == 1)
            fprintf(InputData[AI]->log_file, "   %1d: (%10.4f mm ~ %10.4f mm) NO. OF INTERVALS =           6\n",
                n, InputData[AI]->region.zb[n]*1.0e3, InputData[AI]->region.za[n+1]*1.0e3);

    fprintf(InputData[AI]->log_file, "\n\n\n");
    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->log_file, "%1c", '=');
    fprintf(InputData[AI]->log_file, "\n");

    //  write out the lenses parameters before and after auto-focus

    fprintf(InputData[AI]->log_file, "\n\n\n OPTICAL ELEMENTS DATA BEFORE AUTO-FOCUS STARTS:\n\n");
    fprintf(InputData[AI]->log_file, "%75s\n","   AXIAL  SIZE SCALE           LENS         ");
    fprintf(InputData[AI]->log_file, "%75s\n","POSITION      FACTOR       STRENGTH         ");
    fprintf(InputData[AI]->log_file, "%75s\n","    (mm)              (AT or VOLTS)         ");

    if(InputData[AI]->column.nleb > 0)
    {
        for(i=1; i <= InputData[AI]->column.nleb; ++i)
            fprintf(InputData[AI]->log_file, "\n%22s%2d   %12.4f%12.4f%15.4f",
            "MAGNETIC    LENS",
            i, InputData[AI]->mlens[i].Get_zlb()*1.0e3,
               InputData[AI]->mlens[i].Get_scalb(),
               InputData[AI]->mlens[i].Get_amlb_ini()*InputData[AI]->mlens[i].Get_ex());
        fprintf(InputData[AI]->log_file, "\n");
    }

    if(InputData[AI]->column.nlev > 0)
    {
        for(i=1; i <= InputData[AI]->column.nlev; ++i)
        {
            fprintf(InputData[AI]->log_file, "\n%22s%2d   %12.4f%12.4f%15.4f\n",
            "ELECTRIC    LENS",
            i, InputData[AI]->elens[i].Get_zlv()*1.0e3,
               InputData[AI]->elens[i].Get_scalv(),
               InputData[AI]->elens[i].Get_vele_ini(1));


            for(n=2; n <= InputData[AI]->elens[i].Get_nelec(); ++n)
                    fprintf(InputData[AI]->log_file, "%51s%15.4f\n",
                        "  ", InputData[AI]->elens[i].Get_vele_ini(n));
        }
    }


    if(OpticsAber->Aber_FocusMessage.Pos("fields are overlapped") || OpticsAber->Aber_FocusMessage.Pos("No VARIABLE focusing"))
    {
        fprintf(InputData[AI]->log_file, "\n%s\n", OpticsAber->Aber_FocusMessage.c_str());
        return;
    }


    Write_Out_Non_Focus_Message (1, 1, InputData[AI]->rays.ra_ini, InputData[AI]->rays.ra1_ini, InputData[AI]->rays.rai_ini);


    fprintf(InputData[AI]->log_file, "\n\n\n");
    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->log_file, "%1c", '=');
    fprintf(InputData[AI]->log_file, "\n");

    fprintf(InputData[AI]->log_file, "\n\n\n OPTICAL ELEMENTS DATA AFTER AUTO-FOCUS FAILS:\n\n");
    fprintf(InputData[AI]->log_file, "%75s\n","   AXIAL  SIZE SCALE           LENS         ");
    fprintf(InputData[AI]->log_file, "%75s\n","POSITION      FACTOR       STRENGTH         ");
    fprintf(InputData[AI]->log_file, "%75s\n","    (mm)              (AT or VOLTS)         ");

    if(InputData[AI]->column.nleb > 0)
    {
        for(i=1; i <= InputData[AI]->column.nleb; ++i)
            fprintf(InputData[AI]->log_file, "\n%22s%2d   %12.4f%12.4f%15.4f",
            "MAGNETIC    LENS",
            i, InputData[AI]->mlens[i].Get_zlb()*1.0e3,
               InputData[AI]->mlens[i].Get_scalb(),
               InputData[AI]->mlens[i].Get_amlb()*InputData[AI]->mlens[i].Get_ex());
        fprintf(InputData[AI]->log_file, "\n");
    }

    if(InputData[AI]->column.nlev > 0)
    {
        for(i=1; i <= InputData[AI]->column.nlev; ++i)
        {
            fprintf(InputData[AI]->log_file, "\n%22s%2d   %12.4f%12.4f%15.4f\n",
            "ELECTRIC    LENS",
            i, InputData[AI]->elens[i].Get_zlv()*1.0e3,
               InputData[AI]->elens[i].Get_scalv(),
               InputData[AI]->elens[i].Get_vele(1));


            for(n=2; n <= InputData[AI]->elens[i].Get_nelec(); ++n)
                    fprintf(InputData[AI]->log_file, "%51s%15.4f\n",
                        "  ", InputData[AI]->elens[i].Get_vele(n));
        }
    }

    Write_Out_Non_Focus_Message (2, 1, InputData[AI]->rays.ra, InputData[AI]->rays.ra1, InputData[AI]->rays.rai);
}
//---------------------------------------------------------------------------
void Write_Out_Primary_AB_At_Corner_Of_Image_Plane ()
{
  int   i, m, s, t, b;
  double abacn, abbcn, abac4, abbc4, abac, abbc;

  // set m, s, t and b

  m = InputData[AI]->column.ndem != 0;
  s = InputData[AI]->column.ndes != 0;
  t = InputData[AI]->column.ndet != 0;
  b = (InputData[AI]->focus.fb+InputData[AI]->focus.fb_o) != 0.0;

  //  calculate the beam blurs before and after dynamic correction

  abacn= sqrt(InputData[AI]->abers.abov[1]*InputData[AI]->abers.abov[1]+InputData[AI]->abers.abon[2]*InputData[AI]->abers.abon[2]
         +InputData[AI]->abers.abon[6]*InputData[AI]->abers.abon[6]+InputData[AI]->abers.abon[7]*InputData[AI]->abers.abon[7]);
  abbcn= sqrt(InputData[AI]->abers.abov[1]*InputData[AI]->abers.abov[1]+InputData[AI]->abers.abon[2]*InputData[AI]->abers.abon[2]
         +InputData[AI]->abers.abon[3]*InputData[AI]->abers.abon[3]+InputData[AI]->abers.abon[4]*InputData[AI]->abers.abon[4]
         +InputData[AI]->abers.abon[6]*InputData[AI]->abers.abon[6]);
  abac4= sqrt(InputData[AI]->abers.abo4[2]*InputData[AI]->abers.abo4[2]+InputData[AI]->abers.abo4[6]*InputData[AI]->abers.abo4[6]
         +InputData[AI]->abers.abo4[7]*InputData[AI]->abers.abo4[7]);
  abbc4= sqrt(InputData[AI]->abers.abo4[2]*InputData[AI]->abers.abo4[2]+InputData[AI]->abers.abo4[3]*InputData[AI]->abers.abo4[3]
         +InputData[AI]->abers.abo4[4]*InputData[AI]->abers.abo4[4]+InputData[AI]->abers.abo4[6]*InputData[AI]->abers.abo4[6]);
  abac = sqrt(abacn*abacn+abac4*abac4);
  abbc = sqrt(abbcn*abbcn+abbc4*abbc4);

  Write_Out_3rd_Order_SP_And_CO (m, s, t, b);

  Write_Out_3rd_Order_FC (m, s, t, b);

  Write_Out_3rd_Order_AS (m, s, t, b);

  Write_Out_3rd_Order_DIS (m, s, t, b);

  Write_Out_1st_Order_Chro_AB (m, s, t, b);

  //  write out beam blur before and after dynamic correction

  fprintf(InputData[AI]->res_file, "\n\n");
  for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '-');
  fprintf(InputData[AI]->res_file, "\n\n");

  fprintf(InputData[AI]->res_file, " BEAM BLUR BEFORE DC:   %15.5lf%15.5lf%15.5lf\n\n",
   1.e6*abbcn, 1.e6*abbc4, 1.e6*abbc);
  fprintf(InputData[AI]->res_file, " BEAM BLUR AFTER  DC:   %15.5lf%15.5lf%15.5lf\n",
   1.e6*abacn, 1.e6*abac4, 1.e6*abac);

  fprintf(InputData[AI]->res_file, "\n\n");
}
//---------------------------------------------------------------------------
void Write_Out_3rd_Order_SP_And_CO (int m, int s, int t, int b)
{
  int i;

  for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '=');
  fprintf(InputData[AI]->res_file, "\n\n\n");

  fprintf(InputData[AI]->res_file, "%65s\n\n\n\n",
    "ABERRATIONS AT CORNERS OF DEFLECTION FIELD   (in microns)");

  fprintf(InputData[AI]->res_file, "%54s\n\n\n", "   NORMAL         4-FOLD");

  //  write out the spherical aberration

  fprintf(InputData[AI]->res_file,
   " SPHERICAL ABERRATION ................................... %12.5lf\n",
   1.e6*InputData[AI]->abers.abov[1]);

  //  write out the coma

  fprintf(InputData[AI]->res_file,
   " \n\n COMA ................................................... %12.5lf\n\n",
   1.e6*InputData[AI]->abers.abov[2]);

  if(m)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "MAIN FIELD  ", InputData[AI]->abers.abn[2]*1.e6, InputData[AI]->abers.ab4[2]*1.e6);
  if(s)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "SUB  FIELD  ", InputData[AI]->abers.abn[3]*1.e6, InputData[AI]->abers.ab4[3]*1.e6);
  if(t)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "TERT FIELD  ", InputData[AI]->abers.abn[4]*1.e6, InputData[AI]->abers.ab4[4]*1.e6);
  if(b)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "SHAPED BEAM ", InputData[AI]->abers.abn[5]*1.e6);
}
//---------------------------------------------------------------------------
void Write_Out_3rd_Order_FC (int m, int s, int t, int b)
{
  //  write out the field curvature

  fprintf(InputData[AI]->res_file,
   " \n\n FIELD CURVATURE......................................... %12.5lf\n\n",
   1.e6*InputData[AI]->abers.abov[3]);

  if(m)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "MAIN FIELD  ", InputData[AI]->abers.abn[6]*1.e6);
  if(s)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "SUB  FIELD  ", InputData[AI]->abers.abn[7]*1.e6);
  if(t)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "TERT FIELD  ", InputData[AI]->abers.abn[8]*1.e6);
  if(b)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "SHAPED BEAM ", InputData[AI]->abers.abn[9]*1.e6);

  fprintf(InputData[AI]->res_file, "\n");
  if(m && s)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "HYBRID M-S  ", InputData[AI]->abers.abn[10]*1.e6);
  if(m && t)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "HYBRID M-T  ", InputData[AI]->abers.abn[11]*1.e6);
  if(m && b)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "HYBRID M-B  ", InputData[AI]->abers.abn[12]*1.e6);
  if(s && t)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "HYBRID S-T  ", InputData[AI]->abers.abn[13]*1.e6);
  if(s && b)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "HYBRID S-B  ", InputData[AI]->abers.abn[14]*1.e6);
  if(t && b)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "HYBRID T-B  ", InputData[AI]->abers.abn[15]*1.e6);
}
//---------------------------------------------------------------------------
void Write_Out_3rd_Order_AS (int m, int s, int t, int b)
{
  //  write out the astigmatism

  fprintf(InputData[AI]->res_file,
   " \n\n ASTIGMATISM............................................. %12.5lf\n\n",
   1.e6*InputData[AI]->abers.abov[4]);

  if(m)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "MAIN FIELD  ", InputData[AI]->abers.abn[16]*1.e6, InputData[AI]->abers.ab4[16]*1.e6);
  if(s)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "SUB  FIELD  ", InputData[AI]->abers.abn[17]*1.e6, InputData[AI]->abers.ab4[17]*1.e6);
  if(t)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "TERT FIELD  ", InputData[AI]->abers.abn[18]*1.e6, InputData[AI]->abers.ab4[18]*1.e6);
  if(b)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "SHAPED BEAM ", InputData[AI]->abers.abn[19]*1.e6);

  fprintf(InputData[AI]->res_file, "\n");
  if(m && s)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID M-S  ", InputData[AI]->abers.abn[20]*1.e6, InputData[AI]->abers.ab4[20]*1.e6);
  if(m && t)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID M-T  ", InputData[AI]->abers.abn[21]*1.e6, InputData[AI]->abers.ab4[21]*1.e6);
  if(m && b)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID M-B  ", InputData[AI]->abers.abn[22]*1.e6, InputData[AI]->abers.ab4[22]*1.e6);
  if(s && t)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID S-T  ", InputData[AI]->abers.abn[23]*1.e6, InputData[AI]->abers.ab4[23]*1.e6);
  if(s && b)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID S-B  ", InputData[AI]->abers.abn[24]*1.e6, InputData[AI]->abers.ab4[24]*1.e6);
  if(t && b)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID T-B  ", InputData[AI]->abers.abn[25]*1.e6, InputData[AI]->abers.ab4[25]*1.e6);
}
//---------------------------------------------------------------------------
void Write_Out_3rd_Order_DIS (int m, int s, int t, int b)
{
  //  write out the distortion

  fprintf(InputData[AI]->res_file,
   " \n\n DISTORTION.............................................. %12.5lf\n\n",
   1.e6*InputData[AI]->abers.abov[5]);

  if(m)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "MAIN FIELD  ", InputData[AI]->abers.abn[26]*1.e6, InputData[AI]->abers.ab4[26]*1.e6);
  if(s)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "SUB  FIELD  ", InputData[AI]->abers.abn[27]*1.e6, InputData[AI]->abers.ab4[27]*1.e6);
  if(t)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "TERT FIELD  ", InputData[AI]->abers.abn[28]*1.e6, InputData[AI]->abers.ab4[28]*1.e6);
  if(b)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "SHAPED BEAM ", InputData[AI]->abers.abn[29]*1.e6);

  fprintf(InputData[AI]->res_file, "\n");
  if(m && s)
  {
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID M-M-S", InputData[AI]->abers.abn[30]*1.e6, InputData[AI]->abers.ab4[30]*1.e6);
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID M-S-S", InputData[AI]->abers.abn[31]*1.e6, InputData[AI]->abers.ab4[31]*1.e6);
  }
  if(m && t)
  {
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID M-M-T", InputData[AI]->abers.abn[32]*1.e6, InputData[AI]->abers.ab4[32]*1.e6);
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID M-T-T", InputData[AI]->abers.abn[33]*1.e6, InputData[AI]->abers.ab4[33]*1.e6);
  }
  if(m && b)
  {
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID M-M-B", InputData[AI]->abers.abn[34]*1.e6, InputData[AI]->abers.ab4[34]*1.e6);
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "HYBRID M-B-M", InputData[AI]->abers.abn[35]*1.e6);
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID M-B-B", InputData[AI]->abers.abn[36]*1.e6, InputData[AI]->abers.ab4[36]*1.e6);
  }
  if(s && t)
  {
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID S-S-T", InputData[AI]->abers.abn[37]*1.e6, InputData[AI]->abers.ab4[37]*1.e6);
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID S-T-T", InputData[AI]->abers.abn[38]*1.e6, InputData[AI]->abers.ab4[38]*1.e6);
  }
  if(s && b)
  {
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID S-S-B", InputData[AI]->abers.abn[39]*1.e6, InputData[AI]->abers.ab4[39]*1.e6);
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "HYBRID S-B-S", InputData[AI]->abers.abn[40]*1.e6);
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID S-B-B", InputData[AI]->abers.abn[41]*1.e6, InputData[AI]->abers.ab4[41]*1.e6);
  }
  if(t && b)
  {
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID T-T-B", InputData[AI]->abers.abn[42]*1.e6, InputData[AI]->abers.ab4[42]*1.e6);
   fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
    "HYBRID T-B-T", InputData[AI]->abers.abn[43]*1.e6);
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID T-B-B", InputData[AI]->abers.abn[44]*1.e6, InputData[AI]->abers.ab4[44]*1.e6);
  }

  fprintf(InputData[AI]->res_file, "\n");
  if(m && s && t)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID M-S-T", InputData[AI]->abers.abn[45]*1.e6, InputData[AI]->abers.ab4[45]*1.e6);
  if(m && s && b)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID M-S-B", InputData[AI]->abers.abn[46]*1.e6, InputData[AI]->abers.ab4[46]*1.e6);
  if(m && t && b)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID M-T-B", InputData[AI]->abers.abn[47]*1.e6, InputData[AI]->abers.ab4[47]*1.e6);
  if(s && t && b)
   fprintf(InputData[AI]->res_file, "%24s%15.5lf%15.5lf\n",
    "HYBRID S-T-B", InputData[AI]->abers.abn[48]*1.e6, InputData[AI]->abers.ab4[48]*1.e6);
}
//---------------------------------------------------------------------------
void Write_Out_1st_Order_Chro_AB (int m, int s, int t, int b)
{
  //  write out the chromatic aberration

  fprintf(InputData[AI]->res_file,
   " \n\n CHROMATIC AB............................................ %12.5lf\n\n",
   1.e6*InputData[AI]->abers.abov[6]);

  fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
   "AXIAL       ", InputData[AI]->abers.cabn[1]*1.e6);

  fprintf(InputData[AI]->res_file, "\n");
  if(m)
  fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
   "MAIN FIELD  ", InputData[AI]->abers.cabn[2]*1.e6);
  if(s)
  fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
   "SUB  FIELD  ", InputData[AI]->abers.cabn[3]*1.e6);
  if(t)
  fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
   "TERT FIELD  ", InputData[AI]->abers.cabn[4]*1.e6);
  if(b)
  fprintf(InputData[AI]->res_file, "%24s%15.5lf           -  \n",
   "SHAPED BEAM ", InputData[AI]->abers.cabn[5]*1.e6);
}
//---------------------------------------------------------------------------
void Write_Out_3rd_Order_AB_Coefs()
{
    int m, s, t, b;

    // set m, s, t and b

    m = InputData[AI]->column.ndem != 0;
    s = InputData[AI]->column.ndes != 0;
    t = InputData[AI]->column.ndet != 0;
    b = (InputData[AI]->focus.fb+InputData[AI]->focus.fb_o) != 0.0;

    Print_Out_Heading_of_3rd_Order_AB_Coefs();

    Set_Function_Dependence();

    Print_Out_3rd_Order_Sp_and_Co_Coefs(m, s, t, b);

    Print_Out_3rd_Order_FC_Coefs(m, s, t, b);

    Print_Out_3rd_Order_AS_Coefs(m, s, t, b);

    Print_Out_3rd_Order_Dis_Coefs(m, s, t, b);

    Print_Out_1st_Order_Chro_AB_Coefs(m, s, t, b);
}
//---------------------------------------------------------------------------
void Print_Out_Heading_of_3rd_Order_AB_Coefs()
{
    int i;

    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '=');

    fprintf(InputData[AI]->res_file, "\n\n\n%57s\n\n\n\n",
          "ABERRATION COEFFICIENTS   (in S.I. units)");

    fprintf(InputData[AI]->res_file, "%73s\n", "ISOTROPIC      ANISOTROPIC     FUNCTIONAL");
    fprintf(InputData[AI]->res_file, "%73s\n\n", "   PART            PART        DEPENDENCE");

    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '-');
    fprintf(InputData[AI]->res_file, "\n");
}
//---------------------------------------------------------------------------
void Set_Function_Dependence ()
{
  InputData[AI]->abers.f1[1] = 'A';
  InputData[AI]->abers.f1[2] = 'B';
  InputData[AI]->abers.f1[3] = 'M';
  InputData[AI]->abers.f1[4] = 'S';
  InputData[AI]->abers.f1[5] = 'T';
}
//---------------------------------------------------------------------------
void Print_Out_3rd_Order_Sp_and_Co_Coefs(int m, int s, int t, int b)
{
    enum Fundep {A = 1, B, M, S, T, Ac, Bc, Mc, Sc, Tc};
    int i;

    //  write out spherical aberration

    Write_Out_a_3rd_Order_AB_Coef(A, A, Ac, 1);

    fprintf(InputData[AI]->res_file, "\n");
    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '-');
    fprintf(InputData[AI]->res_file, "\n\n\n");

    //  write out coma

    fprintf(InputData[AI]->res_file, " ***** COMA *****\n\n");

    if(m)
    {
        Write_Out_a_3rd_Order_AB_Coef(A, A, Mc, 1);
        Write_Out_a_3rd_Order_AB_Coef(A, M, Ac, 0);
        Write_Out_a_3rd_Order_AB_Coef(Ac, Ac, Mc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(s)
    {
        Write_Out_a_3rd_Order_AB_Coef(A, A, Sc, 1);
        Write_Out_a_3rd_Order_AB_Coef(A, S, Ac, 0);
        Write_Out_a_3rd_Order_AB_Coef(Ac, Ac, Sc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(t)
    {
        Write_Out_a_3rd_Order_AB_Coef(A, A, Tc, 1);
        Write_Out_a_3rd_Order_AB_Coef(A, T, Ac, 0);
        Write_Out_a_3rd_Order_AB_Coef(Ac, Ac, Tc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(b)
    {
        Write_Out_a_3rd_Order_AB_Coef(A, A, Bc, 1);
        Write_Out_a_3rd_Order_AB_Coef(A, B, Ac, 0);
        fprintf(InputData[AI]->res_file, "\n");
    }
}
//---------------------------------------------------------------------------
void Print_Out_3rd_Order_FC_Coefs(int m, int s, int t, int b)
{
    enum Fundep {A = 1, B, M, S, T, Ac, Bc, Mc, Sc, Tc};
    int i;

    fprintf(InputData[AI]->res_file, "\n");
    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '-');
    fprintf(InputData[AI]->res_file, "\n\n\n");

    //  write out field curvature

    fprintf(InputData[AI]->res_file, " ***** FIELD CURVATURE *****\n\n");

    if(m)
    {
        Write_Out_a_3rd_Order_AB_Coef(A, M, Mc, 1);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(s)
    {
        Write_Out_a_3rd_Order_AB_Coef(A, S, Sc, 1);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(t)
    {
        Write_Out_a_3rd_Order_AB_Coef(A, T, Tc, 1);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(b)
    {
        Write_Out_a_3rd_Order_AB_Coef(A, B, Bc, 1);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(m && s)
    {
        Write_Out_a_3rd_Order_AB_Coef(A, M, Sc, 1);
        Write_Out_a_3rd_Order_AB_Coef(A, S, Mc, 0);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(m && t)
    {
        Write_Out_a_3rd_Order_AB_Coef(A, M, Tc, 1);
        Write_Out_a_3rd_Order_AB_Coef(A, T, Mc, 0);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(m && b)
    {
        Write_Out_a_3rd_Order_AB_Coef(A, M, Bc, 1);
        Write_Out_a_3rd_Order_AB_Coef(A, B, Mc, 0);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(s && t)
    {
        Write_Out_a_3rd_Order_AB_Coef(A, S, Tc, 1);
        Write_Out_a_3rd_Order_AB_Coef(A, T, Sc, 0);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(s && b)
    {
        Write_Out_a_3rd_Order_AB_Coef(A, S, Bc, 1);
        Write_Out_a_3rd_Order_AB_Coef(A, B, Sc, 0);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(t && b)
    {
        Write_Out_a_3rd_Order_AB_Coef(A, T, Bc, 1);
        Write_Out_a_3rd_Order_AB_Coef(A, B, Tc, 0);
        fprintf(InputData[AI]->res_file, "\n");
    }
}
//---------------------------------------------------------------------------
void Print_Out_3rd_Order_AS_Coefs(int m, int s, int t, int b)
{
    enum Fundep {A = 1, B, M, S, T, Ac, Bc, Mc, Sc, Tc};
    int i;

    fprintf(InputData[AI]->res_file, "\n");
    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '-');
    fprintf(InputData[AI]->res_file, "\n\n\n");

    //  write out astigmatism

    fprintf(InputData[AI]->res_file, " ***** ASTIGMATISM *****\n\n");

    if(m)
    {
        Write_Out_a_3rd_Order_AB_Coef(M, M, Ac, 1);
        Write_Out_a_3rd_Order_AB_Coef(Ac, Mc, Mc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(s)
    {
        Write_Out_a_3rd_Order_AB_Coef(S, S, Ac, 1);
        Write_Out_a_3rd_Order_AB_Coef(Ac, Sc, Sc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(t)
    {
        Write_Out_a_3rd_Order_AB_Coef(T, T, Ac, 1);
        Write_Out_a_3rd_Order_AB_Coef(Ac, Tc, Tc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(b)
    {
        Write_Out_a_3rd_Order_AB_Coef(B, B, Ac, 1);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(m && s)
    {
        Write_Out_a_3rd_Order_AB_Coef(M, S, Ac, 1);
        Write_Out_a_3rd_Order_AB_Coef(Ac, Mc, Sc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(m && t)
    {
        Write_Out_a_3rd_Order_AB_Coef(M, T, Ac, 1);
        Write_Out_a_3rd_Order_AB_Coef(Ac, Mc, Tc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(m && b)
    {
        Write_Out_a_3rd_Order_AB_Coef(M, B, Ac, 1);
        Write_Out_a_3rd_Order_AB_Coef(Ac, Mc, Bc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(s && t)
    {
        Write_Out_a_3rd_Order_AB_Coef(S, T, Ac, 1);
        Write_Out_a_3rd_Order_AB_Coef(Ac, Sc, Tc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(s && b)
    {
        Write_Out_a_3rd_Order_AB_Coef(S, B, Ac, 1);
        Write_Out_a_3rd_Order_AB_Coef(Ac, Sc, Bc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(t && b)
    {
        Write_Out_a_3rd_Order_AB_Coef(T, B, Ac, 1);
        Write_Out_a_3rd_Order_AB_Coef(Ac, Tc, Bc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }
}
//---------------------------------------------------------------------------
void Print_Out_3rd_Order_Dis_Coefs(int m, int s, int t, int b)
{
    enum Fundep {A = 1, B, M, S, T, Ac, Bc, Mc, Sc, Tc};
    int i;

    fprintf(InputData[AI]->res_file, "\n");
    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '-');
    fprintf(InputData[AI]->res_file, "\n\n\n");

    //  write out distortion

    fprintf(InputData[AI]->res_file, " ***** DISTORTION *****\n\n");

    if(m)
    {
        Write_Out_a_3rd_Order_AB_Coef(M, M, Mc, 1);
        Write_Out_a_3rd_Order_AB_Coef(Mc, Mc, Mc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(s)
    {
        Write_Out_a_3rd_Order_AB_Coef(S, S, Sc, 1);
        Write_Out_a_3rd_Order_AB_Coef(Sc, Sc, Sc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(t)
    {
        Write_Out_a_3rd_Order_AB_Coef(T, T, Tc, 1);
        Write_Out_a_3rd_Order_AB_Coef(Tc, Tc, Tc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(b)
    {
        Write_Out_a_3rd_Order_AB_Coef(B, B, Bc, 1);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(m && s)
    {
        Write_Out_a_3rd_Order_AB_Coef(M, M, Sc, 1);
        Write_Out_a_3rd_Order_AB_Coef(M, S, Mc, 0);
        fprintf(InputData[AI]->res_file, "\n");

        Write_Out_a_3rd_Order_AB_Coef(M, S, Sc, 0);
        Write_Out_a_3rd_Order_AB_Coef(S, S, Mc, 0);

        Write_Out_a_3rd_Order_AB_Coef(Mc, Mc, Sc, 2);
        Write_Out_a_3rd_Order_AB_Coef(Mc, Sc, Sc, 0);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(m && t)
    {
        Write_Out_a_3rd_Order_AB_Coef(M, M, Tc, 1);
        Write_Out_a_3rd_Order_AB_Coef(M, T, Mc, 0);
        fprintf(InputData[AI]->res_file, "\n");

        Write_Out_a_3rd_Order_AB_Coef(M, T, Tc, 0);
        Write_Out_a_3rd_Order_AB_Coef(T, T, Mc, 0);

        Write_Out_a_3rd_Order_AB_Coef(Mc, Mc, Tc, 2);
        Write_Out_a_3rd_Order_AB_Coef(Mc, Tc, Mc, 0);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(m && b)
    {
        Write_Out_a_3rd_Order_AB_Coef(M, M, Bc, 1);
        Write_Out_a_3rd_Order_AB_Coef(M, B, Mc, 0);
        fprintf(InputData[AI]->res_file, "\n");

        Write_Out_a_3rd_Order_AB_Coef(M, B, Bc, 0);
        Write_Out_a_3rd_Order_AB_Coef(B, B, Mc, 0);

        Write_Out_a_3rd_Order_AB_Coef(Mc, Mc, Bc, 2);
        Write_Out_a_3rd_Order_AB_Coef(Mc, Bc, Bc, 0);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(s && t)
    {
        Write_Out_a_3rd_Order_AB_Coef(S, S, Tc, 1);
        Write_Out_a_3rd_Order_AB_Coef(S, T, Sc, 0);
        fprintf(InputData[AI]->res_file, "\n");

        Write_Out_a_3rd_Order_AB_Coef(S, T, Tc, 0);
        Write_Out_a_3rd_Order_AB_Coef(T, T, Sc, 0);

        Write_Out_a_3rd_Order_AB_Coef(Sc, Sc, Tc, 2);
        Write_Out_a_3rd_Order_AB_Coef(Sc, Tc, Tc, 0);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(s && b)
    {
        Write_Out_a_3rd_Order_AB_Coef(S, S, Bc, 1);
        Write_Out_a_3rd_Order_AB_Coef(S, B, Sc, 0);
        fprintf(InputData[AI]->res_file, "\n");

        Write_Out_a_3rd_Order_AB_Coef(S, B, Bc, 0);
        Write_Out_a_3rd_Order_AB_Coef(B, B, Sc, 0);

        Write_Out_a_3rd_Order_AB_Coef(Sc, Sc, Bc, 2);
        Write_Out_a_3rd_Order_AB_Coef(Sc, Bc, Bc, 0);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(t && b)
    {
        Write_Out_a_3rd_Order_AB_Coef(T, T, Bc, 1);
        Write_Out_a_3rd_Order_AB_Coef(T, B, Tc, 0);
        fprintf(InputData[AI]->res_file, "\n");

        Write_Out_a_3rd_Order_AB_Coef(T, B, Bc, 0);
        Write_Out_a_3rd_Order_AB_Coef(B, B, Tc, 0);

        Write_Out_a_3rd_Order_AB_Coef(Tc, Tc, Bc, 2);
        Write_Out_a_3rd_Order_AB_Coef(Tc, Bc, Bc, 0);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(m && s && t)
    {
        Write_Out_a_3rd_Order_AB_Coef(M, S, Tc, 1);
        Write_Out_a_3rd_Order_AB_Coef(M, T, Sc, 0);
        Write_Out_a_3rd_Order_AB_Coef(S, T, Mc, 0);
        Write_Out_a_3rd_Order_AB_Coef(Mc, Sc, Tc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(m && s && b)
    {
        Write_Out_a_3rd_Order_AB_Coef(M, S, Bc, 1);
        Write_Out_a_3rd_Order_AB_Coef(M, B, Sc, 0);
        Write_Out_a_3rd_Order_AB_Coef(S, B, Mc, 0);
        Write_Out_a_3rd_Order_AB_Coef(Mc, Sc, Bc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(m && t && b)
    {
        Write_Out_a_3rd_Order_AB_Coef(M, T, Bc, 1);
        Write_Out_a_3rd_Order_AB_Coef(M, B, Tc, 0);
        Write_Out_a_3rd_Order_AB_Coef(T, B, Mc, 0);
        Write_Out_a_3rd_Order_AB_Coef(Mc, Tc, Bc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }

    if(s && t && b)
    {
        Write_Out_a_3rd_Order_AB_Coef(S, T, Bc, 1);
        Write_Out_a_3rd_Order_AB_Coef(S, B, Tc, 0);
        Write_Out_a_3rd_Order_AB_Coef(T, B, Sc, 0);
        Write_Out_a_3rd_Order_AB_Coef(Sc, Tc, Bc, 2);
        fprintf(InputData[AI]->res_file, "\n");
    }
}
//---------------------------------------------------------------------------
void Print_Out_1st_Order_Chro_AB_Coefs(int m, int s, int t, int b)
{
    enum Fundep {A = 1, B, M, S, T, Ac, Bc, Mc, Sc, Tc};
    int i;

    fprintf(InputData[AI]->res_file, "\n");
    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '-');
    fprintf(InputData[AI]->res_file, "\n\n\n");

    //  write out chromatic aberration

    fprintf(InputData[AI]->res_file, " ***** CHROMATIC AB *****\n\n\n");

    Write_Out_a_1st_Order_Chro_AB_Coef(A);
    fprintf(InputData[AI]->res_file, "\n\n");

    if(m)
    {
        Write_Out_a_1st_Order_Chro_AB_Coef(M);
        fprintf(InputData[AI]->res_file, "\n\n");
    }

    if(s)
    {
        Write_Out_a_1st_Order_Chro_AB_Coef(S);
        fprintf(InputData[AI]->res_file, "\n\n");
    }

    if(t)
    {
        Write_Out_a_1st_Order_Chro_AB_Coef(T);
        fprintf(InputData[AI]->res_file, "\n\n");
    }

    if(b)
    {
        Write_Out_a_1st_Order_Chro_AB_Coef(B);
        fprintf(InputData[AI]->res_file, "\n\n");
    }

    for(i=1; i <= 78; ++i) fprintf(InputData[AI]->res_file, "%1c", '=');
}
//---------------------------------------------------------------------------
void Write_Out_a_3rd_Order_AB_Coef(int k1, int k2, int k3, int kt)
{
    enum Fundep {A = 1, B, M, S, T, Ac, Bc, Mc, Sc, Tc};

    if(k2 < Ac)
    {
        Set_Sub_Headings_of_3rd_Order_AB_Coefs(k1, k2, k3-5, kt);

        fprintf(InputData[AI]->res_file, " %16.5e%16.5e      %c  %c  %cc \n",
                real(InputData[AI]->abers.wabn[k1][k2][k3-5]),
                imag(InputData[AI]->abers.wabn[k1][k2][k3-5]),
                InputData[AI]->abers.f1[k1], InputData[AI]->abers.f1[k2], InputData[AI]->abers.f1[k3-5]);
    }
    else
    {
        Set_Sub_Headings_of_3rd_Order_AB_Coefs(k1-5, k2-5, k3-5, kt);

        fprintf(InputData[AI]->res_file, " %16.5e%16.5e      %cc %cc %cc \n",
                real(InputData[AI]->abers.wab4[k1-5][k2-5][k3-5]),
                imag(InputData[AI]->abers.wab4[k1-5][k2-5][k3-5]),
                InputData[AI]->abers.f1[k1-5], InputData[AI]->abers.f1[k2-5], InputData[AI]->abers.f1[k3-5]);
    }
}
//---------------------------------------------------------------------------
void Set_Sub_Headings_of_3rd_Order_AB_Coefs
    (int k1, int k2, int k3, int kt)
{
    enum Fundep {A = 1, B, M, S, T, Ac, Bc, Mc, Sc, Tc};
    int a, m, s, t, b;
    char *head;

    if(kt == 0)
    {
        fprintf(InputData[AI]->res_file,"                         ");
        return;
    }
    else
        fprintf(InputData[AI]->res_file,"\n");

    a = (k1 == A || k2 == A || k3  == A);
    m = (k1 == M || k2 == M || k3  == M);
    s = (k1 == S || k2 == S || k3  == S);
    t = (k1 == T || k2 == T || k3  == T);
    b = (k1 == B || k2 == B || k3  == B);

    if(a && !m && !s && !t && !b) head = " SPHERICAL ABERRATION    ";
    if(m && !s && !t && !b)       head = " MAIN FIELD ...    NORMAL";
    if(s && !m && !t && !b)       head = " SUB FIELD ....    NORMAL";
    if(t && !m && !s && !b)       head = " TERT FIELD ...    NORMAL";
    if(b && !m && !s && !t)       head = " SHAPED BEAM ..    NORMAL";

    if(m && s && !t && !b)        head = " HYBRID M-S ...    NORMAL";
    if(m && t && !s && !b)        head = " HYBRID M-T ...    NORMAL";
    if(m && b && !s && !t)        head = " HYBRID M-B ...    NORMAL";
    if(s && t && !m && !b)        head = " HYBRID S-T ...    NORMAL";
    if(s && b && !m && !t)        head = " HYBRID S-B ...    NORMAL";
    if(t && b && !m && !s)        head = " HYBRID T-B ...    NORMAL";

    if(m && s && t && !b)         head = " HYBRID M-S-T .    NORMAL";
    if(m && s && b && !t)         head = " HYBRID M-S-B .    NORMAL";
    if(m && t && b && !s)         head = " HYBRID M-T-B .    NORMAL";
    if(s && t && b && !m)         head = " HYBRID S-T-B .    NORMAL";

    if(m && s && t &&  b)         head = " HYBRID M-S-T-B    NORMAL";

    if(kt == 1) fprintf(InputData[AI]->res_file,"%25s", head);
    else fprintf(InputData[AI]->res_file,"                   4-FOLD");
}
//---------------------------------------------------------------------------
void Write_Out_a_1st_Order_Chro_AB_Coef(int k1)
{
    enum Fundep {A = 1, B, M, S, T, Ac, Bc, Mc, Sc, Tc};

    switch (k1)
    {
        case A: fprintf(InputData[AI]->res_file, " AXIAL                   ");
                break;
        case M: fprintf(InputData[AI]->res_file, " MAIN FIELD ...    NORMAL");
                break;
        case S: fprintf(InputData[AI]->res_file, " SUB FIELD ....    NORMAL");
                break;
        case T: fprintf(InputData[AI]->res_file, " TERT FIELD ...    NORMAL");
                break;
        case B: fprintf(InputData[AI]->res_file, " SHAPED BEAM ..    NORMAL");
                break;
    }

    fprintf(InputData[AI]->res_file, " %16.5e%16.5e      %c  DV/V\n",
        real(InputData[AI]->abers.wabc[k1]), imag(InputData[AI]->abers.wabc[k1]), InputData[AI]->abers.f1[k1]);
}
//---------------------------------------------------------------------------
void Read_Data_From_ResFile()
{
    int i, i_ab = 0, i_ch, num_line, num_i, k1, k2, k3;
    double ax, ay;
    String line_i, InDataS[251];
    Complex W0;
    int sb_count = 0, mf_count = 0, sf_count = 0, tf_count = 0;

    num_line = InputData[AI]->RichEdit1->Lines->Count;

    W0 = Complex(0.0, 0.0);

    //  initialize input data and beam landing slope (normalized)

    InputData[AI]->focus.alpha         = 0.0;
    InputData[AI]->focus.fb            = 0.0;
    InputData[AI]->focus.fm            = 0.0;
    InputData[AI]->focus.fs            = 0.0;
    InputData[AI]->focus.ft            = 0.0;
    InputData[AI]->focus.vi            = 0.0;
    InputData[AI]->focus.dv            = 0.0;
    InputData[AI]->parpro.wb_sli       =
    InputData[AI]->parpro.wm_sli       =
    InputData[AI]->parpro.ws_sli       =
    InputData[AI]->parpro.wt_sli       = W0;

    //  read input data and beam landing slope (normalized)

    for(i=0; i < num_line; ++i)
    {
        line_i = Trim(InputData[AI]->RichEdit1->Lines->Strings[i]);
        num_i = Set_Substrings(line_i, InDataS);

        if(line_i.Pos("APERTURE ANGLE AT IMAGE PLANE"))
            InputData[AI]->focus.alpha = InDataS[num_i].ToDouble()*1.0e-3;
        else if(line_i.Pos("BEAM SIZE AT IMAGE PLANE"))
            InputData[AI]->focus.fb    = InDataS[num_i].ToDouble()*1.0e-3;
        else if(line_i.Pos("FIELD SIZE FOR MAIN DEFLECTION"))
            InputData[AI]->focus.fm    = InDataS[num_i].ToDouble()*1.0e-3;
        else if(line_i.Pos("FIELD SIZE FOR SUB  DEFLECTION"))
            InputData[AI]->focus.fs    = InDataS[num_i].ToDouble()*1.0e-3;
        else if(line_i.Pos("FIELD SIZE FOR TERTIARY DEFLECTION"))
            InputData[AI]->focus.ft    = InDataS[num_i].ToDouble()*1.0e-3;
        else if(line_i.Pos("BEAM VOLTAGE AT IMAGE PLANE"))
            InputData[AI]->focus.vi    = InDataS[num_i].ToDouble();
        else if(line_i.Pos("BEAM VOLTAGE RIPPLE"))
            InputData[AI]->focus.dv    = InDataS[num_i].ToDouble();
        else if(line_i.Pos("SHAPED BEAM") && num_i == 5)
        {
          if(++sb_count == 1)
            InputData[AI]->parpro.wb_sli =
                Complex(InDataS[4].ToDouble(), InDataS[5].ToDouble());
        }
        else if(line_i.Pos("MAIN FIELD") && num_i == 5)
        {
          if(++mf_count == 1)
            InputData[AI]->parpro.wm_sli =
                Complex(InDataS[4].ToDouble(), InDataS[5].ToDouble());
        }
        else if(line_i.Pos("SUB FIELD") && num_i == 5)
        {
          if(++sf_count == 1)
            InputData[AI]->parpro.ws_sli =
                Complex(InDataS[4].ToDouble(), InDataS[5].ToDouble());
        }
        else if(line_i.Pos("TERTIARY FIELD") && num_i == 5)
        {
          if(++tf_count == 1)
            InputData[AI]->parpro.wt_sli =
                Complex(InDataS[4].ToDouble(), InDataS[5].ToDouble());
        }
        else if(line_i.Pos("ABERRATION COEFFICIENTS"))
        {
            i_ab = i;
            break;
        }
    }

    if( InputData[AI]->focus.alpha == 0.0 && i_ab == 0)
     throw Exception(": Invalid aberration result file");

    //  read 3rd order aberration coefficients

    Initialize_AB_Coeffs();

    for(i=i_ab; i < num_line; ++i)
    {
        line_i = Trim(InputData[AI]->RichEdit1->Lines->Strings[i]);

        num_i = Set_Substrings(line_i, InDataS);

        if(   Check_Valid_Data(InDataS[num_i-4])
           && Check_Valid_Data(InDataS[num_i-3]) )
        {
            ax = InDataS[num_i-4].ToDouble();
            ay = InDataS[num_i-3].ToDouble();

            k1 = Set_AB_Dependence(InDataS[num_i-2]);
            k2 = Set_AB_Dependence(InDataS[num_i-1]);
            k3 = Set_AB_Dependence(InDataS[num_i  ]);

            if(InDataS[num_i-2].Length() == 1)
                InputData[AI]->abers.wabn[k1][k2][k3] = Complex(ax, ay);

            if(InDataS[num_i-2].Length() == 2)
                InputData[AI]->abers.wab4[k1][k2][k3] = Complex(ax, ay);
        }
        else if(line_i.Pos("CHROMATIC AB"))
        {
            i_ch = i;
            break;
        }
    }

    //  read 1st order chromatic aberration coefficients

    for(i=i_ch; i < num_line; ++i)
    {
        line_i = Trim(InputData[AI]->RichEdit1->Lines->Strings[i]);

        num_i = Set_Substrings(line_i, InDataS);

        if(   Check_Valid_Data(InDataS[num_i-3])
           && Check_Valid_Data(InDataS[num_i-2]) )
        {
            ax = InDataS[num_i-3].ToDouble();
            ay = InDataS[num_i-2].ToDouble();

            k1 = Set_AB_Dependence(InDataS[num_i-1]);

            InputData[AI]->abers.wabc[k1] = Complex(ax, ay);
        }
    }
}
//---------------------------------------------------------------------------
int Set_AB_Dependence(String FD)
{
    int k;

         if(FD == 'A' || FD == "Ac") k = 1;
    else if(FD == 'B' || FD == "Bc") k = 2;
    else if(FD == 'M' || FD == "Mc") k = 3;
    else if(FD == 'S' || FD == "Sc") k = 4;
    else if(FD == 'T' || FD == "Tc") k = 5;

    return k;
}
//---------------------------------------------------------------------------
void Initialize_AberIO_Memory ()
{
/*
    InputData[AI]->epot.ratio = 0;
    InputData[AI]->epot.vele  = 0;
    InputData[AI]->elens      = 0;
    InputData[AI]->mlens      = 0;
    maindef    = 0;
    subdef     = 0;
    tertdef    = 0;
*/
}
//---------------------------------------------------------------------------
void Free_AberIO_Memory()
{
/*
    delete[] InputData[AI]->epot.ratio;
    delete[] InputData[AI]->epot.vele;
    delete[] InputData[AI]->elens;
    delete[] InputData[AI]->mlens;
    delete[] maindef;
    delete[] subdef;
    delete[] tertdef;
*/
}



//---------------------------------------------------------------------------
int Set_Substrings (string DataString, string InDataS[])
{
    int i, length, i_start[251], i_end[251], n_start, n_check, n_count, SubNum = 0;
    string line;

    if(DataString.length() == 0) return SubNum;

    //  set the substrings

    line = DataString;

    for(i=0; i <= (int)line.length(); ++i)
      if(line[i] == '\t') line[i] = ' ';

    length = (int)line.length();

    for(i=0; i <= (int)line.length(); ++i)
    {
      if( (i == 0 && line[i] != ' ') || (i > 0 && line[i] != ' ' && line[i] != '\t' && line[i-1] == ' ') )
      {
       ++SubNum;
       i_start[SubNum] = i;
      }

      if( (i > 0 && (line[i] == ' ' || line[i] == '\t') && line[i-1] != ' ') || i == length)
       i_end[SubNum] = i;
    }

    for(i=1; i <= SubNum; ++i)
       InDataS[i] = line.substr(i_start[i], i_end[i]-i_start[i]);

/*
    while(length > 0)
    {
     n_check = 0;
     n_start = 0;
     n_count = 0;
     for(i=0; i < line.length(); ++i)
     {
      if(line[i] != ' ' && line[i] != '\t')
      {
       ++n_check;
       if(n_check == 1) n_start = i;
      }

      ++n_count;
      if( (i > 0 && (line[i] == ' ' || line[i] == '\t') && DataString[i-1] != ' ') || i == length-1)
      {
       InDataS[++SubNum] = line.substr(n_start, n_count-1);
       break;
      }
     }

     line = DataString.erase(0, n_count);

     length = (int)line.length();
    }
*/

    return SubNum;
}
//---------------------------------------------------------------------------
int Check_Valid_Data (string InDataS)
{
    int k, error = 0, num_E=0, num_dot=0;

    if( InDataS.length() == 0) error = 1;

    for(k=0; k <= (int)InDataS.length(); ++k) InDataS[k] = toupper(InDataS[k]);

    for(k=0; k < (int)InDataS.length(); ++k)
        if( isalpha(InDataS.c_str()[k]) && InDataS.c_str()[k] != 'E' )
            error = 1;

    if(error == 0)
        for(k=0; k < (int)InDataS.length(); ++k)
            if( InDataS.c_str()[k] == 'E' )
            {
                ++num_E;
                if( k == 0 ) error = 1;
                if( !isdigit(InDataS.c_str()[k-1])
                    && InDataS.c_str()[k-1] != '.' ) error = 1;
                if( !isdigit(InDataS.c_str()[k+1])
                    && InDataS.c_str()[k+1] != '-'
                    && InDataS.c_str()[k+1] != '+')  error = 1;
            }
    if(num_E > 1) error = 1;

    if(error == 0)
        for(k=0; k < (int)InDataS.length(); ++k)
            if( InDataS.c_str()[k] == '-' )
            {
                if( k != 0 && InDataS.c_str()[k-1] != 'E' ) error = 1;
                if( !isdigit(InDataS.c_str()[k+1])
                && InDataS.c_str()[k+1] != '.')  error = 1;
            }

    if(error == 0)
        for(k=0; k < (int)InDataS.length(); ++k)
            if( InDataS.c_str()[k] == '.')
            {
                ++num_dot;
                
                if(k > 0 && k < (int)InDataS.length()-1 )
                {
                  if( !isspace(InDataS.c_str()[k-1])
                    && !isdigit(InDataS.c_str()[k-1])
                    && InDataS.c_str()[k-1] != '-' ) error = 1;
                  if( !isdigit(InDataS.c_str()[k+1])
                    && InDataS.c_str()[k+1] != 'E')   error = 1;
                }
            }

    if(num_dot > 1) error = 1;

    if(error == 0)
        if( (int)InDataS.find(',') >= 0 ) error = 1;


    if(error == 0) return 1;
    else
    {
        InputData[AI]->Error_Line = InDataS.c_str();

        Highlight_Error_Line(InputData[AI]->RichEdit1, 1);

        return 0;
    }
}

