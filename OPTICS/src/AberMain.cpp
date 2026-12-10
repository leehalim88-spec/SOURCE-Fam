//---------------------------------------------------------------------
#include <vcl\Printers.hpp>
#include <stdio.h>
#include <stdlib.h>

#include "AberMain.h"
#include "ChildWin.h"
#include "AberIO.h"
#include "AberCOM.h"
#include "AberGRA.h"
#include "about.h"
#include "EleLens.h"
#include "MagLens.h"
#include "Deflector.h"
#include "FieldFEM.h"
#include "FieldBIO.h"
#include "FieldCDM.h"
#include "OpticsSplash.h"
#include "DynaForm.h"
#include "DynaEDForm.h"
#include "potCOM.h"
#include "IntImage.h"
#include "Display.h"
#include "InputEdit.h"
#include "PlotIcs.h"
#include "ResetPic.h"
#include "FeildBatch.h"
#include "Unit_Overall.h"
#include "AberBatch.h"
#include "GUIPlot.h"
#include "GUI_Security.h"
#include "FC_Process.h"

#pragma hdrstop
#pragma resource "*.dfm"

PlotBox                 box[6];
MeshGraph               mesh_gra;
double                  min_pot, max_pot;

//---------------------------------------------------------------------

TOpticsAber* OpticsAber;
int AI;
double pixel_scale, ratio_h, ratio_w;

//---------------------------------------------------------------------
__fastcall TOpticsAber::TOpticsAber(TComponent *Owner)
	: TForm(Owner)
{
    InputCount = 0;
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::FormCreate(TObject *Sender)
{
        int i;
	Application->OnHint = ShowHint;
	Screen->OnActiveFormChange = UpdateMenuItems;

        for(i=0; i <= 1000; ++i) InputData[i] = NULL;
        for(i=0; i <= 200; ++i)
        {
          BatchFileList[i] = "";
          Aber_BatchFileList[i] = "";
        }
        BatchFileList_Count = 0;
        Aber_BatchFileList_Count = 0;
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::ShowHint(TObject *Sender)
{
	StatusBar->SimpleText = Application->Hint;
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::CreateMDIChild(String Name, int *pass)
{
        String message;
	//--- create a new MDI child window ----

        if(*pass == 1)
        {
          for(int k=1; k <= InputCount; ++k)
                if(Name == InputData[k]->Caption)
                {
//                        throw Exception(" :" + Name + " already opened");

                        *pass = 0;

                        message = Name + " already opened";

                        Application->MessageBox(message.c_str(), "Optics", MB_OK);
                }

          if(*pass == 0) return;
        }

        InputData[++InputCount] = new TMDIChild(Application);
        InputData[  InputCount]->Caption = Name;
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::FileNewItemClick(TObject *Sender)
{
        int pass = 1;

	CreateMDIChild("MEBS Optics - Document" + IntToStr(InputCount + 1), &pass);

        InputData[InputCount]->Panel3->Caption = InputData[InputCount]->Caption;
        InputData[InputCount]->Panel3->Visible = true;
//  HL 4/4/05
        InputData[InputCount]->RichEdit1->Visible = true;

        Set_Valid_Keywords();

        AI = FindIndexOfActiveFile();

        UpdateOpticsMenu(InputCount);
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::FileOpenItemClick(TObject *Sender)
{
        int i_inputclose, width, height, result, pass = 1;
        String message;
        int FS = 0;

        try
        {
                security_check(24);
                
                if (OpenDialog->Execute())
                {
                        CreateMDIChild(OpenDialog->FileName, &pass);
                        if(pass == 0) return;

                        if(InputData[InputCount]->RichEdit1->Lines->Count > 0) InputData[InputCount]->RichEdit1->Clear();

                        InputData[InputCount]->RichEdit1->Lines->LoadFromFile(OpenDialog->FileName);

                        Sort_Out_Input_Lines(InputData[InputCount]->RichEdit1, 1);

                        InputData[InputCount]->RichEdit1->Modified = false;

                        if((InputData[InputCount]->Caption.LowerCase()).Pos(".dat"))
                        {
                                InputData[InputCount]->ListBox1->Visible = true;

                                Find_Input_File_Type(InputData[InputCount]->RichEdit1);
                                InputData[InputCount]->DataType = InputType;
                        }
                        else if((InputData[InputCount]->Caption.LowerCase()).Pos(".ax"))
                        {
                                InputData[InputCount]->RichEdit1->ReadOnly = true;
                                InputData[InputCount]->ListBox1->Visible = false;

                                InputData[InputCount]->DataType = InputType = "AXF";
                        }
                        else if((InputData[InputCount]->Caption.LowerCase()).Pos(".res"))
                        {
                                InputData[InputCount]->RichEdit1->ReadOnly = true;
                                InputData[InputCount]->ListBox1->Visible = false;

                                InputData[InputCount]->DataType = InputType = "RES";
                        }


                        if(InputType == "ABER") Set_Valid_Keywords();

                        UpdateOpticsMenu(InputCount);

                        InputFileName = OpenDialog->FileName;

                        InputData[InputCount]->Panel3->Caption = InputFileName;
                        InputData[InputCount]->Panel3->Visible = true;


                        InputData[InputCount]->Create_Dynamic_Image1();


                        if(InputData[InputCount]->Caption.LowerCase().Pos(".res"))
                        {
                         InputData[InputCount]->Panel5->Visible = false;
                         InputData[InputCount]->ScrollBox1->Visible = false;
                         InputData[InputCount]->Panel1->Visible = false;
                        }
                        else
                        {
                         InputData[InputCount]->Panel5->Visible = true;
                         InputData[InputCount]->ScrollBox1->Visible = true;
                         InputData[InputCount]->Panel1->Visible = true;
                        }

                        if(InputType == "FEM")
                        {
                                Mesh->Enabled  = true;
                                InputData[InputCount]->mesh.type = "coarse";
                                InputData[InputCount]->Panel1->Caption = "FEM";
                                InputData[InputCount]->Panel5->Caption = "Mesh Layout";

                                for(int i=0; i < InputData[InputCount]->RichEdit1->Lines->Count; ++i)
                                        InputData[InputCount]->mesh.data_line[i] = Trim(InputData[InputCount]->RichEdit1->Lines->Strings[i]).c_str();

                                InputData[InputCount]->mesh.data_line_count = InputData[InputCount]->RichEdit1->Lines->Count;

                                Plot_FEM_Mesh(InputData[InputCount]->Image1, 1, 0);

                                InputData[InputCount]->LensDef = InputData[InputCount]->mesh.inc.c_str();

                                InputData[InputCount]->cct_present =
                                InputData[InputCount]->mesh.inc == "Lens Coil" || InputData[InputCount]->mesh.inc == "Lens Circuit" || InputData[InputCount]->mesh.inc == "Lens Saturation";


                                if(InputData[InputCount]->mesh.inc == "Lens Electrode")
                                {
//                                        InputData[InputCount]->Panel3->Caption = "FEM Mesh Data of Electrostatic Lens";

                                        ELens->Enabled = true;
                                        MLens->Enabled = false;
                                        EDef->Enabled  = false;
                                        MDef->Enabled  = false;
                                }
                                else if(InputData[InputCount]->mesh.inc == "Def Electrode")
                                {
//                                        InputData[InputCount]->Panel3->Caption = "FEM Mesh Data of Electrostatic Deflector";

                                        ELens->Enabled = false;
                                        MLens->Enabled = false;
                                        EDef->Enabled  = true;
                                        MDef->Enabled  = false;
                                }
                                else if(InputData[InputCount]->mesh.inc == "Def Coil" || InputData[InputCount]->mesh.inc == "Def Coil-Fe")
                                {
//                                        InputData[InputCount]->Panel3->Caption = "FEM Mesh Data of Magnetic Deflector";

                                        ELens->Enabled = false;
                                        MLens->Enabled = false;
                                        EDef->Enabled  = false;
                                        MDef->Enabled  = true;
                                }
                                else
                                {
//                                        InputData[InputCount]->Panel3->Caption = "FEM Mesh Data of Magnetic Lens";

                                        ELens->Enabled = false;
                                        MLens->Enabled = true;
                                        EDef->Enabled  = false;
                                        MDef->Enabled  = false;
                                }
                        }
                        else if(InputType == "BIO")
                        {
//                                InputData[InputCount]->Panel3->Caption = "Input Data of Pure Magentic Deflection Coil";

                                Mesh->Enabled  = false;
                                InputData[InputCount]->mesh.type = "BIO";
                                InputData[InputCount]->Panel1->Caption = "BIO";
                                InputData[InputCount]->Panel5->Caption = "Diagram of Magnetic Deflection Coil";

                                ELens->Enabled = false;
                                MLens->Enabled = false;
                                EDef->Enabled  = false;
                                MDef->Enabled  = true;

                                for(int i=0; i < InputData[InputCount]->RichEdit1->Lines->Count; ++i)
                                        InputData[InputCount]->mesh.data_line[i] = Trim(InputData[InputCount]->RichEdit1->Lines->Strings[i]).c_str();

                                InputData[InputCount]->mesh.data_line_count = InputData[InputCount]->RichEdit1->Lines->Count;

                                Plot_BIO_Deflector(InputData[InputCount]->Image1, 1, FS);

                                InputData[InputCount]->LensDef = "BIO";
                        }
                        else if(InputType == "CDM")
                        {
//                                InputData[InputCount]->Panel3->Caption = "CDM Data of Electrostatic Deflector";

                                Mesh->Enabled  = false;
                                InputData[InputCount]->mesh.type = "CDM";
                                InputData[InputCount]->Panel1->Caption = "CDM";
                                InputData[InputCount]->Panel5->Caption = "Diagram of Electrostatic Deflector";

                                ELens->Enabled = false;
                                MLens->Enabled = false;
                                EDef->Enabled  = true;
                                MDef->Enabled  = false;


                                for(int i=0; i < InputData[InputCount]->RichEdit1->Lines->Count; ++i)
                                        InputData[InputCount]->mesh.data_line[i] = Trim(InputData[InputCount]->RichEdit1->Lines->Strings[i]).c_str();

                                InputData[InputCount]->mesh.data_line_count = InputData[InputCount]->RichEdit1->Lines->Count;

                                Plot_CDM_Deflector(InputData[InputCount]->Image1, 1, FS);

                                InputData[InputCount]->LensDef = "CDM";
                        }
                        else if(InputType == "AXF")
                        {
//                                InputData[InputCount]->Panel3->Caption = "Axial Field Function Data";

                                Mesh->Enabled  = false;
                                InputData[InputCount]->mesh.type = "";

                                ELens->Enabled = false;
                                MLens->Enabled = false;
                                EDef->Enabled  = false;
                                MDef->Enabled  = false;

                                int dot_pos;
                                String afname;

                                if( (InputData[InputCount]->RichEdit1->Lines->Strings[5].UpperCase()).Pos("V1(") )
                                {
                                        dot_pos  = InputFileName.Pos('.');
                                        afname   = InputFileName.Delete(dot_pos+1, 3) + "axv";
                                        Plot_Original_Fields(InputData[InputCount]->Image1, InputData[InputCount]->RichEdit1, afname, "Electrostatic Unit Potential", 1, 1, FS);
                                }
                                else if( (InputData[InputCount]->RichEdit1->Lines->Strings[5].UpperCase()).Pos("B(") )
                                {
                                        dot_pos  = InputFileName.Pos('.');
                                        afname   = InputFileName.Delete(dot_pos+1, 3) + "axb";
                                        Plot_Original_Fields(InputData[InputCount]->Image1, InputData[InputCount]->RichEdit1, afname, "Magnetic Lens Flux Density", 2, 1, FS);
                                }
                                else if( (InputData[InputCount]->RichEdit1->Lines->Strings[5].UpperCase()).Pos("D1(") )
                                {
                                        dot_pos  = InputFileName.Pos('.');
                                        afname   = InputFileName.Delete(dot_pos+1, 3) + "axd";
                                        Plot_Original_Fields(InputData[InputCount]->Image1, InputData[InputCount]->RichEdit1, afname, "Magnetic Deflection Field", 3, 1, FS);
                                }
                                else if( (InputData[InputCount]->RichEdit1->Lines->Strings[5].UpperCase()).Pos("F1(") )
                                {
                                        dot_pos  = InputFileName.Pos('.');
                                        afname   = InputFileName.Delete(dot_pos+1, 3) + "axf";
                                        Plot_Original_Fields(InputData[InputCount]->Image1, InputData[InputCount]->RichEdit1, afname, "Electrostatic Deflection Field", 4, 1, FS);
                                }

                                InputData[InputCount]->Panel1->Caption = "AXF";

                                InputData[InputCount]->Panel5->Caption = "Axial Field Function Distribution";
                        }
                        else if(InputType == "ABER")
                        {
                                PreSetup();

                                InputData[InputCount]->ScrollBox1->Visible = true;
                                InputData[InputCount]->Panel1->Visible = true;

                                InputData[InputCount]->Create_Dynamic_Image1();
                                Plot_Column_Configuration(InputData[InputCount]->Image1, "Column Configuration", 12, 1, FS);

                                InputData[InputCount]->Panel1->Caption = "COLUMN";

                                InputData[InputCount]->Panel5->Caption = "Column Configuration";
                        }

//                        InputData[InputCount]->Panel3->Visible = true;
                        InputData[InputCount]->RichEdit1->Visible = true;

                        InputData[InputCount]->Panel4->Visible = false;
                        InputData[InputCount]->RichEdit2->Visible = false;

                        InputData[InputCount]->Panel6->Visible = false;
                        InputData[InputCount]->ScrollBox2->Visible = false;
                        InputData[InputCount]->Panel2->Visible = false;
                }
        }
        catch (Exception &E)
        {
                ShowMessage(AnsiString(E.ClassName())+ E.Message);
        }
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::FileCloseItemClick(TObject *Sender)
{
    int i_inputclose;
    String message;

    i_inputclose  = FindIndexOfActiveFile();

    if(i_inputclose)
        InputData[i_inputclose]->Close();
}
//---------------------------------------------------------------------
int __fastcall TOpticsAber::FindIndexOfActiveFile()
{
    int i, IndexInput = 0;

    for(i = 1; i <= InputCount; ++i)
    {
     if(InputData[i] == NULL) continue;
     else if(ActiveMDIChild->Caption == InputData[i]->Caption)
     {
      IndexInput = i;
      break;
     }
    }
    return IndexInput;
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::FileSaveItemClick(TObject *Sender)
{
    int i_save;

    i_save = FindIndexOfActiveFile();

    if(i_save == 0) return;

    if(InputData[i_save]->Caption != "")
    {
        InputData[i_save]->RichEdit1->PlainText = true;

        InputData[i_save]->RichEdit1->Lines->SaveToFile
            (InputData[i_save]->Caption);
        InputData[i_save]->RichEdit1->Modified = false;

        InputData[i_save]->RichEdit1->PlainText = false;
    }
    else
        FileSaveItemClick(Sender);
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::FileSaveAsItemClick(TObject *Sender)
{
    int i_save;
    String Path, asDir, asName, asFileName, message;

   	//---- save current file under new name ----

    try
    {

    i_save = FindIndexOfActiveFile();

    if(SaveDialog->Execute())
    {
      Path = SaveDialog->FileName;

      asDir = ExtractFileDir(Path);
      asName = ExtractFileName(Path);
      asFileName = FileSearch(asName, asDir);

      if (asFileName.IsEmpty())
      {
        if(i_save)
        {
            InputData[i_save]->RichEdit1->PlainText = true;

            if(!SaveDialog->FileName.Pos(".dat") && !SaveDialog->FileName.Pos(".DAT"))
                SaveDialog->FileName = SaveDialog->FileName + ".dat";

            InputData[i_save]->Caption = SaveDialog->FileName;
            InputData[i_save]->RichEdit1->Lines->SaveToFile(SaveDialog->FileName);
            InputData[i_save]->RichEdit1->Modified = false;
            InputData[i_save]->Panel3->Caption = SaveDialog->FileName;

            InputData[i_save]->RichEdit1->PlainText = false;

            InputData[i_save]->Panel4->Visible = false;
            InputData[i_save]->RichEdit2->Visible = false;
            InputData[i_save]->Panel6->Visible = false;
            InputData[i_save]->ScrollBox2->Visible = false;
            InputData[i_save]->Panel2->Visible = false;

            InputFileName = SaveDialog->FileName;

            Find_Input_File_Type(InputData[i_save]->RichEdit1);
            InputData[i_save]->DataType = InputType;

            UpdateOpticsMenu(i_save);

            InputData[i_save]->Panel3->Caption = InputFileName;
            InputData[i_save]->Panel3->Visible = true;

//            InputData[i_save]->Panel5->Visible = true;
//            InputData[i_save]->ScrollBox1->Visible = true;
//            InputData[i_save]->Panel1->Visible = true;
        }
      }
      else
      {
        message = "File "+ asName + " already exists. Replace it?";
         int result = Application->MessageBox(
          message.c_str(), "Optics", MB_YESNOCANCEL);

         if(result == IDYES)
         {
            if(i_save)
            {
                InputData[i_save]->RichEdit1->PlainText = true;

                if(!SaveDialog->FileName.Pos(".dat") && !SaveDialog->FileName.Pos(".DAT"))
                        SaveDialog->FileName = SaveDialog->FileName + ".dat";

                InputData[i_save]->Caption = SaveDialog->FileName;
                InputData[i_save]->RichEdit1->Lines->SaveToFile(SaveDialog->FileName);
                InputData[i_save]->RichEdit1->Modified = false;
                InputData[i_save]->Panel3->Caption = SaveDialog->FileName;

                InputData[i_save]->RichEdit1->PlainText = false;

                InputData[i_save]->Panel4->Visible = false;
                InputData[i_save]->RichEdit2->Visible = false;
                InputData[i_save]->Panel6->Visible = false;
                InputData[i_save]->ScrollBox2->Visible = false;
                InputData[i_save]->Panel2->Visible = false;

                InputFileName = SaveDialog->FileName;

                Find_Input_File_Type(InputData[i_save]->RichEdit1);
                InputData[i_save]->DataType = InputType;

                UpdateOpticsMenu(i_save);

                InputData[i_save]->Panel3->Caption = InputFileName;
                InputData[i_save]->Panel3->Visible = true;


//                InputData[i_save]->Panel5->Visible = true;
//                InputData[i_save]->ScrollBox1->Visible = true;
//                InputData[i_save]->Panel1->Visible = true;
            }
         }

         if(result == IDCANCEL) return;
      }
    }

    }
    catch (Exception &E)
    {
                ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::FileExitItemClick(TObject *Sender)
{
    String message;

    for(int i=1; i <= InputCount; ++i)
    {
        if(InputData[i] == NULL) continue;
        else if(InputData[i]->RichEdit1->Modified)
        {
            message = InputData[i]->Caption;
            message += " has changed. Save changes?";

            int result = Application->MessageBox(message.c_str(),
                         "Optics", MB_YESNOCANCEL);

            if(result == IDYES)
            {
                InputData[i]->RichEdit1->PlainText = true;
                InputData[i]->RichEdit1->Lines->SaveToFile(InputData[i]->Caption);
                InputData[i]->RichEdit1->PlainText = false;
            }

            if(result == IDCANCEL) return;

            InputData[i]->RichEdit1->Modified = false;
        }

        InputData[i] = NULL;

    }

    Close();
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::EditUndoClick(TObject *Sender)
{
    int i_undo = FindIndexOfActiveFile();

    if(i_undo > 0)
     SendMessage(InputData[i_undo]->RichEdit1->Handle, WM_UNDO, 0, 0);

}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::CutItemClick(TObject *Sender)
{
	//---- cut selection to clipboard ----

    int i_cut = FindIndexOfActiveFile();

    if(i_cut > 0)
     InputData[i_cut]->RichEdit1->CutToClipboard();
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::CopyItemClick(TObject *Sender)
{
    int i_copy;

    //---- copy selection to clipboard ----

    i_copy = FindIndexOfActiveFile();

    if(i_copy)
        InputData[i_copy]->RichEdit1->CopyToClipboard();
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::PasteItemClick(TObject *Sender)
{
	//---- paste from clipboard ----

    int i_paste = FindIndexOfActiveFile();

    if(i_paste > 0)
     InputData[i_paste]->RichEdit1->PasteFromClipboard();
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::SelectAllClick(TObject *Sender)
{
    int i_selectall = FindIndexOfActiveFile();

    if(i_selectall > 0)
     InputData[i_selectall]->RichEdit1->SelectAll();
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::WindowCascadeItemClick(TObject *Sender)
{
	Cascade();
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::WindowTileItemClick(TObject *Sender)
{
	Tile();
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::WindowArrangeItemClick(TObject *Sender)
{
	ArrangeIcons();
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::WindowMinimizeItemClick(TObject *Sender)
{
	int i;

	//---- Must be done backwards through the MDIChildren array ----
	for (i=MDIChildCount-1; i >= 0; i--)
		MDIChildren[i]->WindowState = wsMinimized;
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::UpdateMenuItems(TObject *Sender)
{
        int id;


	FileCloseItem->Enabled = MDIChildCount > 0;
	FileSaveItem->Enabled = MDIChildCount > 0;
	FileSaveAsItem->Enabled = MDIChildCount > 0;
	CutItem->Enabled = MDIChildCount > 0;
	CopyItem->Enabled = MDIChildCount > 0;
	PasteItem->Enabled = MDIChildCount > 0;
	SaveBtn->Enabled = MDIChildCount > 0;
	CutBtn->Enabled = MDIChildCount > 0;
	CopyBtn->Enabled = MDIChildCount > 0;
	PasteBtn->Enabled = MDIChildCount > 0;
	WindowCascadeItem->Enabled = MDIChildCount > 0;
	WindowTileItem->Enabled = MDIChildCount > 0;
	WindowArrangeItem->Enabled = MDIChildCount > 0;
	WindowMinimizeItem->Enabled = MDIChildCount > 0;

        Panel7->Enabled = MDIChildCount > 0;

        if(MDIChildCount == 0)
        {
          InputCount = 0;
          for(int i=0; i <= 1000; ++i) InputData[i] = NULL;

          FieldComputation->Enabled = false;
          BeamFocus->Enabled = false;
          Aberrations->Enabled = false;
          Plot->Enabled = false;

          Panel7->Enabled = false;
          return;
        }

        id = FindIndexOfActiveFile();

        if(id > 0) UpdateOpticsMenu(id);
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::UpdateOpticsMenu(int id)
{
         if(InputData[id]->DataType == "")
         {
                FieldComputation->Enabled = false;
                BeamFocus->Enabled = false;
                Aberrations->Enabled = false;
                Plot->Enabled  = false;
                return;
         }

         if(InputData[id]->DataType == "ABER")
         {
                FieldComputation->Enabled = false;
                Mesh->Enabled             = false;
                EquiPotLine->Enabled      = false;
                MagDC->Enabled      = false;
                EleDP->Enabled      = false;

                BeamFocus->Enabled = true;
                AutoFocus->Enabled = true;
                ManualFocus->Enabled = true;

                Aberrations->Enabled = true;

                Plot->Enabled  = true;
                ColumnConfiguration->Enabled  = true;
                MLensField->Enabled   = true;
                ELensField->Enabled   = true;
                MainDefField->Enabled = true;
                SubDefField->Enabled  = true;
                TertDefField->Enabled = true;
                FocusRays->Enabled    = true;
                MainDefRay->Enabled   = true;
                SubDefRay->Enabled    = true;
                TertDefRay->Enabled   = true;

                if(InputData[id]->AbCoeff_Done == 1 && InputData[id]->RichEdit2->Enabled == true) AberrationEffect->Enabled = true;
                else AberrationEffect->Enabled = false;
         }
         else if(InputData[id]->DataType == "FEM" ||
                 InputData[id]->DataType == "BIO" ||
                 InputData[id]->DataType == "CDM")
         {
                FieldComputation->Enabled = true;

                if(InputData[id]->LensDef == "Lens Electrode")
                {
                        ELens->Enabled = true;
                        MLens->Enabled = false;
                        EDef->Enabled  = false;
                        MDef->Enabled  = false;
                }
                else if(InputData[id]->LensDef == "Def Electrode" || InputData[id]->LensDef == "CDM")
                {
                        ELens->Enabled = false;
                        MLens->Enabled = false;
                        EDef->Enabled  = true;
                        MDef->Enabled  = false;
                }
                else if(InputData[id]->LensDef == "Def Coil" || InputData[id]->LensDef == "Def Coil-Fe" || InputData[id]->LensDef == "BIO")
                {
                        ELens->Enabled = false;
                        MLens->Enabled = false;
                        EDef->Enabled  = false;
                        MDef->Enabled  = true;
                }
                else
                {
                        ELens->Enabled = false;
                        MLens->Enabled = true;
                        EDef->Enabled  = false;
                        MDef->Enabled  = false;
                }

                if(InputData[id]->DataType == "FEM")
                {
                        Mesh->Enabled = true;
                        EquiPotLine->Enabled      = false;

                        MagDC->Enabled      = false;
                        EleDP->Enabled      = false;
                }
                else
                {
                        Mesh->Enabled = false;
                        EquiPotLine->Enabled = false;

                        if(InputData[id]->DataType == "BIO")
                        {
                                MagDC->Enabled      = true;
                                EleDP->Enabled      = false;
                        }
                        else if(InputData[id]->DataType == "CDM")
                        {
                                MagDC->Enabled      = false;
                                EleDP->Enabled      = true;
                        }
                }

                BeamFocus->Enabled = false;
                Aberrations->Enabled = false;

                Plot->Enabled  = true;
                ColumnConfiguration->Enabled  = false;
                MLensField->Enabled   = false;
                ELensField->Enabled   = false;
                MainDefField->Enabled = false;
                SubDefField->Enabled  = false;
                TertDefField->Enabled = false;
                FocusRays->Enabled    = false;
                MainDefRay->Enabled   = false;
                SubDefRay->Enabled    = false;
                TertDefRay->Enabled   = false;

                AberrationEffect->Enabled = false;
         }
         else if(InputData[id]->DataType == "AXF")
         {
                FieldComputation->Enabled = false;
                Mesh->Enabled             = false;
                EquiPotLine->Enabled      = false;
                MagDC->Enabled      = false;
                EleDP->Enabled      = false;

                BeamFocus->Enabled = false;
                AutoFocus->Enabled = false;
                ManualFocus->Enabled = false;

                Aberrations->Enabled = false;

                Plot->Enabled  = false;
         }
         else if(InputData[id]->DataType == "RES")
         {
                FieldComputation->Enabled = false;
                Mesh->Enabled             = false;
                EquiPotLine->Enabled      = false;
                MagDC->Enabled      = false;
                EleDP->Enabled      = false;

                BeamFocus->Enabled = false;
                AutoFocus->Enabled = false;
                ManualFocus->Enabled = false;

                Aberrations->Enabled = false;

                Plot->Enabled  = true;
                ColumnConfiguration->Enabled  = false;
                MLensField->Enabled   = false;
                ELensField->Enabled   = false;
                MainDefField->Enabled = false;
                SubDefField->Enabled  = false;
                TertDefField->Enabled = false;
                FocusRays->Enabled    = false;
                MainDefRay->Enabled   = false;
                SubDefRay->Enabled    = false;
                TertDefRay->Enabled   = false;

                AberrationEffect->Enabled = true;
         }
}
//---------------------------------------------------------------------
void __fastcall TOpticsAber::FormDestroy(TObject *Sender)
{
	Screen->OnActiveFormChange = NULL;
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::HelpAboutItemClick(TObject *Sender)
{
    AboutBox->ShowModal();
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::AutoFocusClick(TObject *Sender)
{
    TCursor Save_Cursor = Screen->Cursor;
    Screen->Cursor = crHourGlass;    // Show hourglass cursor

    Aber_FocusMessage = "";
    try
    {
// HL 4/3/05
        if( InputData[AI]->RichEdit1->Modified == true ) PreSetup();
//        PreSetup();

        //  set FocusStatus flag to Auto for active input
        //  and blank for others

        InputData[AI]->FocusStatus = "Auto";

        if(InputData[AI]->Panel2->Caption != "FOCUS_RAY")
        {
          InputData[AI]->Zoom2_H = InputData[AI]->Zoom2_V = 1.0;
          InputData[AI]->Panel2->Width =InputData[AI]->Panel2_Width0;
          InputData[AI]->Panel2->Height =InputData[AI]->Panel2_Height0;
        }

        if(InputData[AI]->focus.mcr > 0)
        {
                InputData[AI]->ScrollBox2->Visible = true;
                InputData[AI]->Panel2->Visible = true;
                InputData[AI]->Create_Dynamic_Image2();
//  HL 7/3/05
//                InputData[AI]->Panel6->Caption = "Focusing and Field Rays";
                InputData[AI]->Panel6->Caption = "Fundamental Rays and Image Rotation Angle";

                Do_Autofocus_Cycles();
        }
        else
        {
                InputData[AI]->Create_Dynamic_Image2();

                Find_Image_Planes();

                InputData[AI]->ScrollBox2->Visible = true;
                InputData[AI]->Panel2->Visible = true;
        }

        InputData[AI]->Panel2->Caption = "FOCUS_RAY";
    }
    catch (Exception &E)
    {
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


        if(AberBatch_Form->RunClick == 1)
        {
                Aber_BatchFocusFail = 1;
                Aber_FocusMessage = "Batch Focus Fail";
                Screen->Cursor = Save_Cursor; // always restore the cursor
                return;
        }


        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    Screen->Cursor = Save_Cursor; // always restore the cursor
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::Find_Input_File_Type(TRichEdit* REdit)
{
    String line2, line4, line, InDataS[251];
    int i, data2, num_line4;

    InputType = "";

    for(i=0; i <= REdit->Lines->Count+1; ++i)
    {
       line = REdit->Lines->Strings[i].UpperCase();
       if(line.Pos("OBJECT PLANE")) InputType = "ABER";
    }

    if(InputType == "ABER") return;

    line2 = Trim(REdit->Lines->Strings[1]);
    Set_Substrings(line2, InDataS);

    if( Check_Valid_Data (InDataS[2]) )
        data2 = InDataS[2].ToInt();
    else throw Exception(": Invalid data on line 2 of input field data file");

    line4 = Trim(REdit->Lines->Strings[3]);
    num_line4 = Set_Substrings(line4, InDataS);

    if(data2 == 1 || data2 == 0)
        InputType = "FEM";
    else if(data2 != 1 && data2 != 0 && num_line4 == 6)
        InputType = "BIO";
    else if(data2 != 1 && data2 != 0 && num_line4 == 9)
        InputType = "CDM";
}
//---------------------------------------------------------------------------
FILE* __fastcall TOpticsAber::Open_Output_Field_Files(String ext, String *fname)
{
    int    dot_pos;
    FILE* fp;
    String InputName;

    InputName = InputFileName;

    dot_pos  = InputName.LowerCase().Pos(".dat");
    *fname   = InputName.Delete(dot_pos+1, 3) + ext;
    fp       = fopen((*fname).c_str(), "w");

    return fp;
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::PreSetup()
{
    //  find the ref. of active Input Data File

    AI = FindIndexOfActiveFile();

    //  check if a valid aber input data fiele

    Check_Valid_aber_Input_File(AI);

    //  if beam focus is done or PreSetup is done, return

//    if(InputData[AI]->FocusStatus == "Auto" || InputData[AI]->FocusStatus == "Manual") return;
    if(InputData[AI]->FocusStatus == "OK" && InputData[AI]->RichEdit1->Modified == false) return;

    Read_Aber_Input_Data();

    InputData[AI]->Allocate_Memory_of_AberCOM(1);

    //  set computation intervals, axial field functions and compute
    //  paraxial focusing rays

    Compute_Focusing_Fields_and_Rays();

    //  compute deflection rays

    Compute_Deflection_Rays ();

    //  compute column image rotation angle as function of z

    double eta = 1.7589e11;
    double ak  = sqrt(eta/2.0);

    for(int j=1; j <=   InputData[AI]->column.nj; ++j)
        InputData[AI]->aux.theta1[j] = 0.5*ak*InputData[AI]->lfield.b[j]/sqrt(InputData[AI]->lfield.va[j]);

    Integrate_A_Function
        (InputData[AI]->rays.z, InputData[AI]->aux.theta1,   InputData[AI]->column.nj, InputData[AI]->parpro.theta);
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::Check_Valid_aber_Input_File(int AI)
{
    String line, caption;
    int    num_line, BadAberFile = 1;

    caption = InputData[AI]->Caption.LowerCase();

    if( caption.Pos(".dat") && !caption.Pos('[') )
    {
        num_line = InputData[AI]->RichEdit1->Lines->Count;

        for(int i=0; i < num_line; ++i)
        {
            line = Trim(InputData[AI]->RichEdit1->Lines->Strings[i]).UpperCase();
            if( line.Pos("TITLE") )
            {
                --BadAberFile;
                break;
            }
        }

        if( BadAberFile )
            throw Exception (": Invalid imaging conditions data file");
    }
    else
        throw Exception (": Invalid imaging conditions data file");
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::ELensFieldClick(TObject *Sender)
{
  int FS = 0;
    try
    {
        AI = FindIndexOfActiveFile();

        //  if beam focus is not done, do PreSetup

        if( InputData[AI]->FocusStatus == "" || InputData[AI]->RichEdit1->Modified == true ) PreSetup();

        if(InputData[AI]->Panel2->Caption != "EL_FIELD")
        {
          InputData[AI]->Zoom2_H = InputData[AI]->Zoom2_V = 1.0;
          InputData[AI]->Panel2->Width =InputData[AI]->Panel2_Width0;
          InputData[AI]->Panel2->Height =InputData[AI]->Panel2_Height0;
        }

        InputData[AI]->ScrollBox2->Visible = true;
        InputData[AI]->Panel2->Visible = true;
        InputData[AI]->Create_Dynamic_Image2();

//        InputData[AI]->Image2->Enabled = true;
//        InputData[AI]->Image2->Transparent = false;

        Plot_Field_and_Rays(InputData[AI]->Image2, "Electrostatic Lens Potential", 1, 1, FS);

        InputData[AI]->Panel2->Caption = "EL_FIELD";
//        InputData[AI]->Panel2->Visible = true;
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::MLensFieldClick(TObject *Sender)
{
  int FS=0;
    try
    {
        AI = FindIndexOfActiveFile();

        //  if beam focus is not done, do PreSetup

        if( InputData[AI]->FocusStatus == "" || InputData[AI]->RichEdit1->Modified == true ) PreSetup();

        if(InputData[AI]->Panel2->Caption != "ML_FIELD")
        {
          InputData[AI]->Zoom2_H = InputData[AI]->Zoom2_V = 1.0;
          InputData[AI]->Panel2->Width =InputData[AI]->Panel2_Width0;
          InputData[AI]->Panel2->Height =InputData[AI]->Panel2_Height0;
        }

        InputData[AI]->ScrollBox2->Visible = true;
        InputData[AI]->Panel2->Visible = true;

        InputData[AI]->Create_Dynamic_Image2();
//        InputData[AI]->Image2->Enabled = true;
//        InputData[AI]->Image2->Transparent = false;

        Plot_Field_and_Rays(InputData[AI]->Image2, "Magnetic Lens Flux Density", 2, 1, FS);

        InputData[AI]->Panel2->Caption = "ML_FIELD";
//        InputData[AI]->Panel2->Visible = true;
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::MainDefFieldClick(TObject *Sender)
{
  int FS=0;
    try
    {
        AI = FindIndexOfActiveFile();

        //  if beam focus is not done, do PreSetup

        if( InputData[AI]->FocusStatus == "" || InputData[AI]->RichEdit1->Modified == true ) PreSetup();

        if(InputData[AI]->Panel2->Caption != "MD_FIELD")
        {
          InputData[AI]->Zoom2_H = InputData[AI]->Zoom2_V = 1.0;
          InputData[AI]->Panel2->Width =InputData[AI]->Panel2_Width0;
          InputData[AI]->Panel2->Height =InputData[AI]->Panel2_Height0;
        }

        InputData[AI]->ScrollBox2->Visible = true;
        InputData[AI]->Panel2->Visible = true;

        InputData[AI]->Create_Dynamic_Image2();
//        InputData[AI]->Image2->Enabled = true;
//        InputData[AI]->Image2->Transparent = false;

        Plot_Field_and_Rays(InputData[AI]->Image2, "Main Deflection Field", 3, 1, FS);

        InputData[AI]->Panel2->Caption = "MD_FIELD";
//        InputData[AI]->Panel2->Visible = true;
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::SubDefFieldClick(TObject *Sender)
{
  int FS=0;
    try
    {
        AI = FindIndexOfActiveFile();

        //  if beam focus is not done, do PreSetup

        if( InputData[AI]->FocusStatus == "" || InputData[AI]->RichEdit1->Modified == true ) PreSetup();

        if(InputData[AI]->Panel2->Caption != "SD_FIELD")
        {
          InputData[AI]->Zoom2_H = InputData[AI]->Zoom2_V = 1.0;
          InputData[AI]->Panel2->Width =InputData[AI]->Panel2_Width0;
          InputData[AI]->Panel2->Height =InputData[AI]->Panel2_Height0;
        }

        InputData[AI]->ScrollBox2->Visible = true;
        InputData[AI]->Panel2->Visible = true;

        InputData[AI]->Create_Dynamic_Image2();
//        InputData[AI]->Image2->Enabled = true;
//        InputData[AI]->Image2->Transparent = false;

        Plot_Field_and_Rays(InputData[AI]->Image2, "Sub Deflection Field", 4, 1, FS);

        InputData[AI]->Panel2->Caption = "SD_FIELD";
//        InputData[AI]->Panel2->Visible = true;
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::TertDefFieldClick(TObject *Sender)
{
  int FS=0;
    try
    {
        AI = FindIndexOfActiveFile();

       //  if beam focus is not done, do PreSetup

        if( InputData[AI]->FocusStatus == "" || InputData[AI]->RichEdit1->Modified == true ) PreSetup();

        if(InputData[AI]->Panel2->Caption != "TD_FIELD")
        {
          InputData[AI]->Zoom2_H = InputData[AI]->Zoom2_V = 1.0;
          InputData[AI]->Panel2->Width =InputData[AI]->Panel2_Width0;
          InputData[AI]->Panel2->Height =InputData[AI]->Panel2_Height0;
        }

        InputData[AI]->ScrollBox2->Visible = true;
        InputData[AI]->Panel2->Visible = true;

        InputData[AI]->Create_Dynamic_Image2();
//        InputData[AI]->Image2->Enabled = true;
//        InputData[AI]->Image2->Transparent = false;

        Plot_Field_and_Rays(InputData[AI]->Image2, "Tertiary Deflection Field", 5, 1, FS);

        InputData[AI]->Panel2->Caption = "TD_FIELD";
//        InputData[AI]->Panel2->Visible = true;
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::FocusRaysClick(TObject *Sender)
{
  int FS=0;
    try
    {
        AI = FindIndexOfActiveFile();

        //  if beam focus is not done, do PreSetup

        if( InputData[AI]->FocusStatus == "" || InputData[AI]->RichEdit1->Modified == true ) PreSetup();

        if(InputData[AI]->Panel2->Caption != "FOCUS_RAY")
        {
          InputData[AI]->Zoom2_H = InputData[AI]->Zoom2_V = 1.0;
          InputData[AI]->Panel2->Width =InputData[AI]->Panel2_Width0;
          InputData[AI]->Panel2->Height =InputData[AI]->Panel2_Height0;
        }

        InputData[AI]->ScrollBox2->Visible = true;
        InputData[AI]->Panel2->Visible = true;

        InputData[AI]->Create_Dynamic_Image2();
//        InputData[AI]->Image2->Enabled = true;
//        InputData[AI]->Image2->Transparent = false;

        Plot_Field_and_Rays(InputData[AI]->Image2, "Paraxial Focusing Ray", 6, 1, FS);

        InputData[AI]->Panel2->Caption = "FOCUS_RAY";
//        InputData[AI]->Panel2->Visible = true;
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::MainDefRayClick(TObject *Sender)
{
  int FS=0;
    try
    {
        AI = FindIndexOfActiveFile();

        //  if beam focus is not done, do PreSetup

        if( InputData[AI]->FocusStatus == "" || InputData[AI]->RichEdit1->Modified == true ) PreSetup();

        if(InputData[AI]->Panel2->Caption != "MD_RAY")
        {
          InputData[AI]->Zoom2_H = InputData[AI]->Zoom2_V = 1.0;
          InputData[AI]->Panel2->Width =InputData[AI]->Panel2_Width0;
          InputData[AI]->Panel2->Height =InputData[AI]->Panel2_Height0;
        }

        InputData[AI]->ScrollBox2->Visible = true;
        InputData[AI]->Panel2->Visible = true;

        InputData[AI]->Create_Dynamic_Image2();
//        InputData[AI]->Image2->Enabled = true;
//        InputData[AI]->Image2->Transparent = false;

        Plot_Field_and_Rays(InputData[AI]->Image2, "Main Deflection Ray", 7, 1, FS);

        InputData[AI]->Panel2->Caption = "MD_RAY";
//        InputData[AI]->Panel2->Visible = true;
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::SubDefRayClick(TObject *Sender)
{
  int FS=0;
    try
    {
        AI = FindIndexOfActiveFile();

        //  if beam focus is not done, do PreSetup

        if( InputData[AI]->FocusStatus == "" || InputData[AI]->RichEdit1->Modified == true ) PreSetup();

        if(InputData[AI]->Panel2->Caption != "SD_RAY")
        {
          InputData[AI]->Zoom2_H = InputData[AI]->Zoom2_V = 1.0;
          InputData[AI]->Panel2->Width =InputData[AI]->Panel2_Width0;
          InputData[AI]->Panel2->Height =InputData[AI]->Panel2_Height0;
        }

        InputData[AI]->ScrollBox2->Visible = true;
        InputData[AI]->Panel2->Visible = true;

        InputData[AI]->Create_Dynamic_Image2();
//        InputData[AI]->Image2->Enabled = true;
//        InputData[AI]->Image2->Transparent = false;

        Plot_Field_and_Rays(InputData[AI]->Image2, "Sub Deflection Ray", 8, 1, FS);

        InputData[AI]->Panel2->Caption = "SD_RAY";
//        InputData[AI]->Panel2->Visible = true;
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::TertDefRayClick(TObject *Sender)
{
  int FS=0;
    try
    {
        AI = FindIndexOfActiveFile();

        //  if beam focus is not done, do PreSetup

        if( InputData[AI]->FocusStatus == "" || InputData[AI]->RichEdit1->Modified == true ) PreSetup();

        if(InputData[AI]->Panel2->Caption != "TD_RAY")
        {
          InputData[AI]->Zoom2_H = InputData[AI]->Zoom2_V = 1.0;
          InputData[AI]->Panel2->Width =InputData[AI]->Panel2_Width0;
          InputData[AI]->Panel2->Height =InputData[AI]->Panel2_Height0;
        }

        InputData[AI]->ScrollBox2->Visible = true;
        InputData[AI]->Panel2->Visible = true;

        InputData[AI]->Create_Dynamic_Image2();
//        InputData[AI]->Image2->Enabled = true;
//        InputData[AI]->Image2->Transparent = false;

        Plot_Field_and_Rays(InputData[AI]->Image2, "Tertiary Deflection Ray", 9, 1, FS);

        InputData[AI]->Panel2->Caption = "TD_RAY";
//        InputData[AI]->Panel2->Visible = true;
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::ManualFocusClick(TObject *Sender)
{
  int FS=0;
    Aber_FocusMessage = "";
    try
    {
//  HL 4/3/05
        InputData[AI]->FocusStatus = "Manual";
        InputData[AI]->RichEdit2->Enabled = false;
        OpticsAber->UpTo3rdOrder->Enabled  = false;
        OpticsAber->AberrationEffect->Enabled  = false;

        PreSetup();

        //  set FocusStatus flag to Manual for active input
        //  and blank for others

        InputData[AI]->FocusStatus = "Manual";

        if(InputData[AI]->Panel2->Caption != "FOCUS_RAY")
        {
          InputData[AI]->Zoom2_H = InputData[AI]->Zoom2_V = 1.0;
          InputData[AI]->Panel2->Width =InputData[AI]->Panel2_Width0;
          InputData[AI]->Panel2->Height =InputData[AI]->Panel2_Height0;
        }

//  HL 7/3/05
//                InputData[AI]->Panel6->Caption = "Focusing and Field Rays";
                InputData[AI]->Panel6->Caption = "Fundamental Rays and Image Rotation Angle";

        if(InputData[AI]->focus.mcr > 0)
        {
                Compute_Focusing_Fields_and_Rays();

//                Modify_Paraxial_Rays_for_Aperture_Case (InputData[AI]->rays.wb);

                InputData[AI]->ScrollBox2->Visible = true;
                InputData[AI]->Panel2->Visible = true;

                InputData[AI]->Create_Dynamic_Image2();

                Plot_Field_and_Rays(InputData[AI]->Image2, "Paraxial Focusing Ray", 6, 1, FS);
        }
        else
        {
                InputData[AI]->Create_Dynamic_Image2();

                Find_Image_Planes();

                InputData[AI]->ScrollBox2->Visible = true;
                InputData[AI]->Panel2->Visible = true;
        }

        InputData[AI]->Panel2->Caption = "FOCUS_RAY";
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::UpTo3rdOrderClick(TObject *Sender)
{
    TCursor Save_Cursor = Screen->Cursor;
    Screen->Cursor = crHourGlass;    // Show hourglass cursor

    AI = FindIndexOfActiveFile();

    Open_Aber_Output_Files();

    Compute_2nd_Derivatives_of_Rays();

    Reset_Deflection_Functions();

    Normalize_Paraxial_Rays();

    Compute_3rd_Order_Geo_AB_Coefs();

    Compute_1st_Order_Chro_AB_Coefs();

    Compute_Primary_AB_At_Corner_Of_Image_Plane();

    Write_Out_Aber_Input_Data();

    Write_Out_1st_Order_Properties();

    Write_Out_Primary_AB_At_Corner_Of_Image_Plane();

    Write_Out_3rd_Order_AB_Coefs();

    Screen->Cursor = Save_Cursor; // always restore the cursor

    Show_Aber_Output_ResFile();

    UpTo3rdOrder->Enabled = false;
    AberrationEffect->Enabled  = true;
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::Show_Aber_Output_ResFile()
{
    fclose(InputData[AI]->res_file);

    if(InputData[AI]->res_file)
    {
        InputData[AI]->RichEdit2->Enabled = true;
        InputData[AI]->RichEdit2->Visible = true;
        InputData[AI]->RichEdit2->Lines->LoadFromFile(InputData[AI]->OutputResName);

        InputData[AI]->Panel4->Caption = InputData[AI]->OutputResName;
        InputData[AI]->Panel4->Visible = true;
    }

    InputData[AI]->AbCoeff_Done = 1;
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::AberrationEffectClick(TObject *Sender)
{
    try
    {
      AI = FindIndexOfActiveFile();

      if(InputData[AI]->DataType == "RES")
          Read_Data_From_ResFile();
      else if(InputData[AI]->Panel2->Caption != "SPOTS" && InputData[AI]->Panel2->Caption != "CURRENT")
      {
          InputData[AI]->Zoom2_H = InputData[AI]->Zoom2_V = 1.0;
          InputData[AI]->Panel2->Width =InputData[AI]->Panel2_Width0;
          InputData[AI]->Panel2->Height =InputData[AI]->Panel2_Height0;
      }

      IcsForm->Set_PlotIcs_Table();

      IcsForm->ShowModal();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::List_ResFileNames()
{
/*
    String ResName1;
    int i;

    AberIcsTable->ComboBox1b->Clear();

    if(OutputResName[AI] != "") ResName1 = OutputResName[AI];
    else                        ResName1 = InputData[AI]->Caption;

    AberIcsTable->ComboBox1b->Text = ResName1;
    AberIcsTable->ComboBox1b->Items->Add(ResName1);

    for(i=1; i <= InputCount; ++i)
        if(  (OutputResName[i].LowerCase()).Pos(".res")
           && OutputResName[i] != ResName1 )
                AberIcsTable->ComboBox1b->Items->Add(OutputResName[i]);

    for(i=1; i <= InputCount; ++i)
        if(  (InputData[i]->Caption.LowerCase()).Pos(".res")
           && InputData[i]->Caption != ResName1 )
                AberIcsTable->ComboBox1b->Items->Add(InputData[i]->Caption);
*/
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::FilePrintItemClick(TObject *Sender)
{
    int print_input;

    print_input  = FindIndexOfActiveFile();

    PrintDialog->Options << poSelection;

    // print a file

    if(PrintDialog->Execute())
    {
        switch (PrintDialog->PrintRange)
        {
            case    prSelection:

                    RichEditSel->Clear();
                    if(print_input > 0)
                    {
                        if(InputData[print_input]->RichEdit1->SelLength > 0)
                            RichEditSel->Lines->Add
                            (InputData[print_input]->RichEdit1->SelText);

                        RichEditSel->Print(InputData[print_input]->Caption);
                    }

                    break;

            default:

                    if(print_input > 0)
                        InputData[print_input]->RichEdit1->Print(InputData[print_input]->Caption);
                    break;
        }
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::CoarseMeshClick(TObject *Sender)
{
    try
    {
        AI = FindIndexOfActiveFile();

        if(AI == 0)
                throw Exception(": No input data file opened");
        else
        {
                if(InputData[AI]->Panel3->Caption.Pos("MEBS Optics - Document"))
                        throw Exception(": The input data has not been saved yet!");

                if(InputData[AI]->DataType != "FEM")
                        throw Exception(": The input data file is not a valid first-order FEM mesh data file");
        }


        InputData[AI]->mesh.type = "coarse";

        for(int i=0; i < InputData[AI]->RichEdit1->Lines->Count; ++i)
                InputData[AI]->mesh.data_line[i] = Trim(InputData[AI]->RichEdit1->Lines->Strings[i]).c_str();

        InputData[AI]->mesh.data_line_count = InputData[AI]->RichEdit1->Lines->Count;

        InputData[AI]->Create_Dynamic_Image1();
        Plot_FEM_Mesh(InputData[AI]->Image1, 1, 0);

        EquiPotLine->Enabled  = true;
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::FineMeshClick(TObject *Sender)
{
    try
    {
        AI = FindIndexOfActiveFile();

        if(AI == 0)
                throw Exception(": No input data file opened");
        else
        {
                if(InputData[AI]->Panel3->Caption.Pos("MEBS Optics - Document"))
                        throw Exception(": The input data has not been saved yet!");

                if(InputData[AI]->DataType != "FEM")
                        throw Exception(": The input data file is not a valid first-order FEM mesh data file");
        }


        InputData[AI]->mesh.type = "fine";

        for(int i=0; i < InputData[AI]->RichEdit1->Lines->Count; ++i)
                InputData[AI]->mesh.data_line[i] = Trim(InputData[AI]->RichEdit1->Lines->Strings[i]).c_str();

        InputData[AI]->mesh.data_line_count = InputData[AI]->RichEdit1->Lines->Count;

        InputData[AI]->Create_Dynamic_Image1();
        Plot_FEM_Mesh(InputData[AI]->Image1, 1, 0);

        EquiPotLine->Enabled  = true;
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::ELensClick(TObject *Sender)
{
    String afname, potname;
    int FS = 0;

    try
    {
        Set_FEM_Mesh();

        if(InputData[AI]->mesh.inc != "Lens Electrode")
            throw Exception(": Invalid electrostatic lens mesh data file");

        InputData[AI]->af_file = Open_Output_Field_Files("axv", &afname);

        if(InputData[AI]->mesh.pot_output)
            InputData[AI]->pot_file = Open_Output_Field_Files("pot", &potname);

        FCP_Form->Show();

        Compute_Lens_Electrode_Field();

        Show_Output_AF_File(afname);

        FCP_Form->ListBox1->Clear();
        FCP_Form->Close();

        if(InputData[AI]->mesh.pot_output) fclose(InputData[AI]->pot_file);

        Plot_Original_Fields(InputData[AI]->Image2, InputData[AI]->RichEdit2, afname, "Electrostatic Unit Potential", 1, 1, FS);
    }
    catch (Exception &E)
    {
        fclose(InputData[AI]->af_file);

        if(InputData[AI]->mesh.pot_output) fclose(InputData[AI]->pot_file);

        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::MLensClick(TObject *Sender)
{
    String afname, potname;
    int FS = 0;

    try
    {
        Set_FEM_Mesh();

        if(   InputData[AI]->mesh.inc != "Lens Coil"    && InputData[AI]->mesh.inc != "Lens Polepiece"
           && InputData[AI]->mesh.inc != "Lens Circuit" && InputData[AI]->mesh.inc != "Lens Saturation")
            throw Exception(": Invalid magnetic lens mesh data file");

        InputData[AI]->af_file = Open_Output_Field_Files("axb", &afname);

        if(InputData[AI]->mesh.pot_output > 0)
            InputData[AI]->pot_file = Open_Output_Field_Files("pot", &potname);

        if(InputData[AI]->cct_present && InputData[AI]->mesh.pot_output > 1)
            InputData[AI]->cct_file = Open_Output_Field_Files("cct", &potname);

        FCP_Form->Show();

        if(InputData[AI]->mesh.inc == "Lens Polepiece")  Compute_Lens_Polepiece_Field();
        if(InputData[AI]->mesh.inc == "Lens Circuit" || InputData[AI]->mesh.inc == "Lens Coil") Compute_Lens_Circuit_Field();
        if(InputData[AI]->mesh.inc == "Lens Saturation") Compute_Saturation_Lens_Field();

        FCP_Form->ListBox1->Clear();
        FCP_Form->Close();

        Show_Output_AF_File(afname);

        if(InputData[AI]->mesh.pot_output > 0) fclose(InputData[AI]->pot_file);

        if(InputData[AI]->cct_present && InputData[AI]->mesh.pot_output > 1) fclose(InputData[AI]->cct_file);

        Plot_Original_Fields(InputData[AI]->Image2, InputData[AI]->RichEdit2, afname, "Magnetic Lens Flux Density", 2, 1, FS);
    }
    catch (Exception &E)
    {
        fclose(InputData[AI]->af_file);

        if(InputData[AI]->mesh.pot_output > 0) fclose(InputData[AI]->pot_file);
        if(InputData[AI]->cct_present && InputData[AI]->mesh.pot_output > 1) fclose(InputData[AI]->cct_file);

        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::MDefClick(TObject *Sender)
{
    String afname, potname;
    int FS = 0;
    try
    {
        if(InputData[AI]->DataType == "BIO")
        {
            InputData[AI]->af_file = Open_Output_Field_Files("axd", &afname);

            Compute_Pure_Coil_Defl_Field();
        }
        else
        {
            Set_FEM_Mesh();

            if(InputData[AI]->mesh.inc != "Def Coil" && InputData[AI]->mesh.inc != "Def Coil-Fe")
                throw Exception(": Invalid magnetic deflector mesh data file");

            InputData[AI]->af_file = Open_Output_Field_Files("axd", &afname);

            if(InputData[AI]->mesh.pot_output)
                InputData[AI]->pot_file = Open_Output_Field_Files("pot", &potname);

            FCP_Form->Show();

            Compute_Mag_Defl_Field();

            if(InputData[AI]->mesh.pot_output > 0) fclose(InputData[AI]->pot_file);

            FCP_Form->ListBox1->Clear();
            FCP_Form->Close();
        }

        Show_Output_AF_File(afname);

        Plot_Original_Fields(InputData[AI]->Image2, InputData[AI]->RichEdit2, afname, "Magnetic Deflection Field", 3, 1, FS);
    }
    catch (Exception &E)
    {
        fclose(InputData[AI]->af_file);

        if(InputData[AI]->mesh.pot_output) fclose(InputData[AI]->pot_file);

        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::EDefClick(TObject *Sender)
{
    String afname, potname;
    int FS=0;
    try
    {
        if(InputData[AI]->DataType == "CDM")
        {
            InputData[AI]->af_file = Open_Output_Field_Files("axf", &afname);

            FCP_Form->Show();

            Compute_Electrode_Defl_Field();
        }
        else
        {
            Set_FEM_Mesh();

            if(InputData[AI]->mesh.inc != "Def Electrode")
                throw Exception(": Invalid electrostatic deflector mesh data file");

            InputData[AI]->af_file = Open_Output_Field_Files("axf", &afname);

            if(InputData[AI]->mesh.pot_output)
                InputData[AI]->pot_file = Open_Output_Field_Files("pot", &potname);

            FCP_Form->Show();

            Compute_Ele_Defl_Field();

            if(InputData[AI]->mesh.pot_output > 0) fclose(InputData[AI]->pot_file);
        }

        FCP_Form->ListBox1->Clear();
        FCP_Form->Close();

        Show_Output_AF_File(afname);

        Plot_Original_Fields(InputData[AI]->Image2, InputData[AI]->RichEdit2, afname, "Electrostatic Deflection Field", 4, 1, FS);
    }
    catch (Exception &E)
    {
        fclose(InputData[AI]->af_file);

        if(InputData[AI]->mesh.pot_output) fclose(InputData[AI]->pot_file);

        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::Show_Output_AF_File(String fname)
{
    fclose(InputData[AI]->af_file);

    if(InputData[AI]->af_file)
    {
        InputData[AI]->RichEdit2->Lines->LoadFromFile(fname);

        InputData[AI]->RichEdit2->Enabled = true;
        InputData[AI]->RichEdit2->Visible = true;
        InputData[AI]->RichEdit2->ReadOnly = true;
//        InputData[AI]->RichEdit1->Modified = false;

        InputData[AI]->ScrollBox2->Visible = true;
        InputData[AI]->Panel2->Visible = true;

        InputData[AI]->Create_Dynamic_Image2();

        InputData[AI]->Panel2->Caption = "AXIAL FIELD";

        InputData[AI]->Panel4->Caption = fname;
        InputData[AI]->Panel4->Visible = true;

        InputData[AI]->Panel6->Caption = "Axial Field Functions";
        InputData[AI]->Panel6->Visible = true;

        InputData[AI]->FEMField_Done = 1;
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::EquiPotLineClick(TObject *Sender)
{
    int    dot_pos;
    String pot_filename;

    UnitOverall_Form->Overall_RadioButton->Checked = false;

    if( !ActiveMDIChild->Caption.Pos("Mesh") )
    {
        dot_pos = ActiveMDIChild->Caption.Pos('.');
        pot_filename = ActiveMDIChild->Caption.Delete(dot_pos+1, 3) + "pot";
    }
    else
    {
        pot_filename = ActiveMDIChild->Caption.Delete(1, 22);
        dot_pos = pot_filename.Pos('.');
        pot_filename = pot_filename.Delete(dot_pos+1, 4) + "pot";
    }

    try
    {
        AI = FindIndexOfActiveFile();

        if(InputData[AI]->RichEdit1->Modified && !InputData[AI]->FEMField_Done)
        {
            Application->MessageBox ("The FEM mesh data has been modofied, compute the field first",
            "Optics", MB_OK);
            return;
        }

        InputData[AI]->pot_file = fopen(pot_filename.c_str(), "r");

        if(InputData[AI]->pot_file == NULL)
            throw Exception(": Can't open file: " + pot_filename);

        if(InputData[AI]->mesh.inc == "Lens Electrode")
        {
            ElensDefForm = new TNewEDForm(Application, InputData[AI]->mesh.n_pot);
            ElensDefForm->ShowModal();
        }
        else if ((int)(InputData[AI]->mesh.inc).find("Def") >= 0)
        {
            ElensDefForm = new TNewEDForm(Application, 1);
            ElensDefForm->ShowModal();
        }
        else
        {
            Compute_Mlens_Potential();

            EquiPotForm = new TNewForm(Application, 1);
            EquiPotForm->ShowModal();
        }

        fclose(InputData[AI]->pot_file);
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::ColumnConfigurationClick(TObject *Sender)
{
  int FS=0;
    try
    {
        AI = FindIndexOfActiveFile();

    //  if beam focus is not done, do PreSetup

        if( InputData[AI]->FocusStatus == "" || InputData[AI]->RichEdit1->Modified == true ) PreSetup();

        InputData[AI]->ScrollBox1->Visible = true;
        InputData[AI]->Panel1->Visible = true;

        InputData[AI]->Create_Dynamic_Image1();
        Plot_Column_Configuration(InputData[AI]->Image1, "Column Configuration", 12, 1, FS);

        InputData[AI]->Panel1->Caption = "COLUMN";

    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::FieldComputationClick(TObject *Sender)
{
    Valid_Field_Data = 0;
    int FS = 0;
    try
    {
        security_check(24);
        
        AI = FindIndexOfActiveFile();

        if(AI > 0)
        {
         for(int i=0; i <= InputData[AI]->RichEdit1->Lines->Count+1; ++i)
                InputData[AI]->mesh.data_line[i] = Trim(InputData[AI]->RichEdit1->Lines->Strings[i]).c_str();

         InputData[AI]->mesh.data_line_count = InputData[AI]->RichEdit1->Lines->Count;

         InputData[AI]->Create_Dynamic_Image1();
         if(InputData[AI]->DataType == "FEM")
         {
                Plot_FEM_Mesh(InputData[AI]->Image1, 1, 0);
         }
         else if(InputData[AI]->DataType == "BIO")
         {
                Plot_BIO_Deflector(InputData[AI]->Image1, 1, FS);
         }
         else if(InputData[AI]->DataType == "CDM")
         {
                Plot_CDM_Deflector(InputData[AI]->Image1, 1, FS);
         }
        }

        Valid_Field_Data = 1;
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::BeamFocusClick(TObject *Sender)
{
        try
        {
                security_check(24);
        }
        catch (Exception &E)
        {
                ShowMessage(AnsiString(E.ClassName())+ E.Message);
        }

        AI = FindIndexOfActiveFile();
        if(AI > 0) ColumnConfigurationClick(0);
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::MagDCClick(TObject *Sender)
{
  int FS = 0;
  try
  {
    AI = FindIndexOfActiveFile();

    if(AI == 0)
        throw Exception(": No input data file opened");
    else
    {
      if(InputData[AI]->Panel3->Caption.Pos("MEBS Optics - Document"))
        throw Exception(": The input data has not been saved yet!");

      if(InputData[AI]->DataType != "BIO")
        throw Exception(": The input file is not a valid Bio-Savart format data for a magnetic deflection yoke");
    }


    for(int i=0; i <= InputData[AI]->RichEdit1->Lines->Count+1; ++i)
      InputData[AI]->mesh.data_line[i] = Trim(InputData[AI]->RichEdit1->Lines->Strings[i]).c_str();

    InputData[AI]->mesh.data_line_count = InputData[AI]->RichEdit1->Lines->Count;

    InputData[AI]->Create_Dynamic_Image1();
    Plot_BIO_Deflector(InputData[AI]->Image1, 1, FS);
  }
  catch (Exception &E)
  {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
  }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::EleDPClick(TObject *Sender)
{
  int FS =0;

  try
  {
    AI = FindIndexOfActiveFile();

    if(AI == 0)
        throw Exception(": No input data file opened");
    else
    {
        if(InputData[AI]->Panel3->Caption.Pos("MEBS Optics - Document"))
                throw Exception(": The input data has not been saved yet!");

        if(InputData[AI]->DataType != "CDM")
                throw Exception(": The input file is not a valid CDM format data for an electrostatic deflector");
    }


    for(int i=0; i <= InputData[AI]->RichEdit1->Lines->Count+1; ++i)
      InputData[AI]->mesh.data_line[i] = Trim(InputData[AI]->RichEdit1->Lines->Strings[i]).c_str();

    InputData[AI]->mesh.data_line_count = InputData[AI]->RichEdit1->Lines->Count;

    InputData[AI]->Create_Dynamic_Image1();
    Plot_CDM_Deflector(InputData[AI]->Image1, 1, FS);
  }
  catch (Exception &E)
  {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
  }
}
//---------------------------------------------------------------------------

void __fastcall TOpticsAber::FormClose(TObject *Sender,
      TCloseAction &Action)
{
        Action = caFree;
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::ShowAxf_ButtonClick(TObject *Sender)
{
        int dot_pos;
        String afname;
        int FS=0;

        AI = FindIndexOfActiveFile();
        try
        {
          AI = FindIndexOfActiveFile();

          if(AI == 0)
                throw Exception(": No input data file opened");
          else if(InputData[AI]->Panel3->Caption.Pos("MEBS Optics - Document"))
                throw Exception(": The input data has not been saved yet!");
          else if(InputData[AI]->DataType == "AXF")
                return;
          else if(InputData[AI]->DataType != "FEM" && InputData[AI]->DataType != "BIO" && InputData[AI]->DataType != "CDM")
                throw Exception(": The input file is not a field data file");

          if(InputData[AI]->FEMField_Done == 0)
                  throw Exception(": Axial Field Function file has not been generated yet, please do field computation first");

          if(InputData[AI]->Panel2->Caption != "AXIAL FIELD")
          {
            InputData[AI]->Zoom2_H = InputData[AI]->Zoom2_V = 1.0;
            InputData[AI]->Panel2->Width = InputData[AI]->Panel2_Width0;
            InputData[AI]->Panel2->Height = InputData[AI]->Panel2_Height0;
          }

          if( ELens->Enabled == true )
                UnitOverall_Form->ShowModal();
          else if( MLens->Enabled == true )
          {
                dot_pos  = InputData[AI]->Caption.Pos('.');
                afname   = InputData[AI]->Caption.Delete(dot_pos+1, 3) + "axb";
                Show_Output_AF_File(afname);
                Plot_Original_Fields(InputData[AI]->Image2, InputData[AI]->RichEdit2, afname, "Magnetic Lens Flux Density", 2, 1, FS);
          }
          else if( MDef->Enabled == true )
          {
                dot_pos  = InputData[AI]->Caption.Pos('.');
                afname   = InputData[AI]->Caption.Delete(dot_pos+1, 3) + "axd";
                Show_Output_AF_File(afname);
                Plot_Original_Fields(InputData[AI]->Image2, InputData[AI]->RichEdit2, afname, "Magnetic Deflection Field", 3, 1, FS);
          }
          else if( EDef->Enabled == true )
          {
                dot_pos  = InputData[AI]->Caption.Pos('.');
                afname   = InputData[AI]->Caption.Delete(dot_pos+1, 3) + "axf";
                Show_Output_AF_File(afname);
                Plot_Original_Fields(InputData[AI]->Image2, InputData[AI]->RichEdit2, afname, "Electrostatic Deflection Field", 4, 1, FS);
          }

          InputData[AI]->Panel2->Caption = "AXIAL FIELD";

          InputData[AI]->Panel5->Caption = "Axial Field Function Distribution";
        }
        catch (Exception &E)
        {
          ShowMessage(AnsiString(E.ClassName())+ E.Message);
        }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::ShowPot_ButtonClick(TObject *Sender)
{
    int dot_pos;
    String afname;

    try
    {
        AI = FindIndexOfActiveFile();

        if(InputData[AI]->Panel3->Caption.Pos("MEBS Optics - Document"))
                throw Exception(": The input data has not been saved yet!");

        if(InputData[AI]->DataType != "FEM")
                throw Exception(": The input data file is not a valid first-order FEM mesh data file");

        if(InputData[AI]->FEMField_Done)
        {
                dot_pos  = InputData[AI]->Caption.Pos('.');
                afname   = InputData[AI]->Caption.Delete(dot_pos+1, 3) + "pot";

                InputData[AI]->pot_file = fopen(afname.c_str(), "r");

                if(InputData[AI]->pot_file == NULL)
                        throw Exception(": Can't open file: " + afname);

                Show_Output_AF_File(afname);

                fclose(InputData[AI]->pot_file);

        }
        else
                  throw Exception(": POT file has not been generated yet, please do field computation first");
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "FEM" && InputData[AI]->FEMField_Done && InputData[AI]->mesh.pot_output > 0) EquiPotLineClick(0);

}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::BatchJob_FieldClick(TObject *Sender)
{
        String message;

        InputCount_BeforeBatch = InputCount;

        if(BatchFileList_Count > 0)
        {
                FieldBatch_Form->FieldBatch_ListBox->Clear();

                for(int k = 0; k < BatchFileList_Count; ++k)
                {
                        for(int i=1; i <= InputCount; ++i)
                                if(InputData[i] != NULL && InputData[i]->Caption == BatchFileList[k])
                                {
                                        if (InputData[i]->RichEdit1->Modified  == true)
                                        {
                                                message = InputData[i]->Caption + " has not been saved yet";

                                                Application->MessageBox(message.c_str(), "Optics", MB_OK);

                                                return;
                                        }
                                        else
                                                InputData[i]->Close();
                                }
                        FieldBatch_Form->FieldBatch_ListBox->Items->Add(BatchFileList[k]);
                }
        }

        AppDeactivate(0);
//        FieldBatch_Form->ShowModal();
        FieldBatch_Form->Show();
        FieldBatch_Form->BringToFront();
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::AppDeactivate(TObject *Sender)
{
        Application->Minimize();
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::FieldRun_ButtonClick(TObject *Sender)
{
        try
        {
                AI = FindIndexOfActiveFile();

                if(AI == 0)
                        throw Exception(": No input data file opened");
                else
                {
                 if(InputData[AI]->Panel3->Caption.Pos("MEBS Optics - Document"))
                        throw Exception(": The input data has not been saved yet!");

                 if(InputData[AI]->DataType != "FEM" && InputData[AI]->DataType != "BIO" && InputData[AI]->DataType != "CDM")
                        throw Exception(": The input file is not a valid field data file");
                }
        }
        catch (Exception &E)
        {
                ShowMessage(AnsiString(E.ClassName())+ E.Message);
        }

        FieldComputationClick(0);
        if(Valid_Field_Data == 0) return;

                if(InputType == "FEM")
                {
                        InputData[AI]->LensDef = InputData[AI]->mesh.inc.c_str();

                        if(InputData[AI]->mesh.inc == "Lens Electrode")
                        {
                                OpticsAber->ELens->Enabled = true;
                                OpticsAber->MLens->Enabled = false;
                                OpticsAber->EDef->Enabled = false;
                                OpticsAber->MDef->Enabled = false;
                                OpticsAber->ELensClick(0);
                        }
                        else if(InputData[AI]->mesh.inc == "Def Electrode")
                        {
                                OpticsAber->ELens->Enabled = false;
                                OpticsAber->MLens->Enabled = false;
                                OpticsAber->EDef->Enabled = true;
                                OpticsAber->MDef->Enabled = false;
                                OpticsAber->EDefClick(0);
                        }
                        else if(InputData[AI]->mesh.inc == "Def Coil" || InputData[AI]->mesh.inc == "Def Coil-Fe")
                        {
                                OpticsAber->ELens->Enabled = false;
                                OpticsAber->MLens->Enabled = false;
                                OpticsAber->EDef->Enabled = false;
                                OpticsAber->MDef->Enabled = true;
                                OpticsAber->MDefClick(0);
                        }
                        else
                        {
                                OpticsAber->ELens->Enabled = false;
                                OpticsAber->MLens->Enabled = true;
                                OpticsAber->EDef->Enabled = false;
                                OpticsAber->MDef->Enabled = false;
                                OpticsAber->MLensClick(0);
                        }
                }
                else if(InputType == "BIO")
                {
                        OpticsAber->ELens->Enabled = false;
                        OpticsAber->MLens->Enabled = false;
                        OpticsAber->EDef->Enabled = false;
                        OpticsAber->MDef->Enabled = true;
                        OpticsAber->MDefClick(0);
                }
                else if(InputType == "CDM")
                {
                        OpticsAber->ELens->Enabled = false;
                        OpticsAber->MLens->Enabled = false;
                        OpticsAber->EDef->Enabled = true;
                        OpticsAber->MDef->Enabled = false;
                        OpticsAber->EDefClick(0);
                }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::ShowCct_ButtonClick(TObject *Sender)
{
    int dot_pos;
    String afname;

    try
    {
        AI = FindIndexOfActiveFile();

        if(InputData[AI]->Panel3->Caption.Pos("MEBS Optics - Document"))
                throw Exception(": The input data has not been saved yet!");

        if(InputData[AI]->DataType == "FEM" && InputData[AI]->cct_present)
        {
                if(InputData[AI]->FEMField_Done)
                {
                  dot_pos  = InputData[AI]->Caption.Pos('.');
                  afname   = InputData[AI]->Caption.Delete(dot_pos+1, 3) + "cct";
                  Show_Output_AF_File(afname);
                }
                else
                  throw Exception(": CCT file has not been generated yet, please do field computation first");
        }
        else
                throw Exception(": CCT file contains the magentic flux density at each mesh node.  No CCT file was generated for this data specification");
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::Check_Valid_Column_Data()
{
        AI = FindIndexOfActiveFile();

        if(AI == 0)
                throw Exception(": No input data file opened");
        else if(InputData[AI]->Panel3->Caption.Pos("MEBS Optics - Document"))
                throw Exception(": The input data has not been saved yet!");
        else if(InputData[AI]->DataType != "ABER")
                throw Exception(": The input data file is not a valid imaging conditions data file");
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::Column_SpeedButtonClick(TObject *Sender)
{
    try
    {
        Check_Valid_Column_Data();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "ABER") ColumnConfigurationClick(0);
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::AF_SpeedButtonClick(TObject *Sender)
{
    try
    {
        Check_Valid_Column_Data();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "ABER")
    {
      ColumnConfigurationClick(0);
      InputData[AI]->Image1->Repaint();
      AutoFocusClick(0);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::MF_SpeedButtonClick(TObject *Sender)
{
    try
    {
        Check_Valid_Column_Data();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "ABER")
    {
      ColumnConfigurationClick(0);
      InputData[AI]->Image1->Repaint();
      ManualFocusClick(0);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::Aberration_SpeedButtonClick(TObject *Sender)
{
    try
    {
        Check_Valid_Column_Data();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "ABER")
    {
        if(UpTo3rdOrder->Enabled == true)
                UpTo3rdOrderClick(0);
        else
                Application->MessageBox("The beam must be focused before computing the aberrations", "Optics", MB_OK);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::ELF_SpeedButtonClick(TObject *Sender)
{
    try
    {
        Check_Valid_Column_Data();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "ABER") ELensFieldClick(0);
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::MLF_SpeedButtonClick(TObject *Sender)
{
    try
    {
        Check_Valid_Column_Data();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "ABER") MLensFieldClick(0);
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::MDF_SpeedButtonClick(TObject *Sender)
{
    try
    {
        Check_Valid_Column_Data();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "ABER") MainDefFieldClick(0);
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::SDF_SpeedButtonClick(TObject *Sender)
{
    try
    {
        Check_Valid_Column_Data();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "ABER")
      SubDefFieldClick(0);
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::TDF_SpeedButtonClick(TObject *Sender)
{
    try
    {
        Check_Valid_Column_Data();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "ABER") TertDefFieldClick(0);
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::FR_SpeedButtonClick(TObject *Sender)
{
    try
    {
        Check_Valid_Column_Data();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "ABER") FocusRaysClick(0);
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::MDR_SpeedButtonClick(TObject *Sender)
{
    try
    {
        Check_Valid_Column_Data();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "ABER") MainDefRayClick(0);
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::SDR_SpeedButtonClick(TObject *Sender)
{
    try
    {
        Check_Valid_Column_Data();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "ABER") SubDefRayClick(0);
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::TDR_SpeedButtonClick(TObject *Sender)
{
    try
    {
        Check_Valid_Column_Data();
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "ABER") TertDefRayClick(0);
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::AB_Effect_SpeedButtonClick(TObject *Sender)
{
    try
    {
        AI = FindIndexOfActiveFile();

        if(AI == 0)
                throw Exception(": No input data file opened");
        else if(InputData[AI]->Panel3->Caption.Pos("MEBS Optics - Document"))
                throw Exception(": The input data has not been saved yet!");
        else if(InputData[AI]->DataType != "ABER" && InputData[AI]->DataType != "RES")
                throw Exception(": The input data file is neither a valid imaging conditions data file nor a aberration results file");
    }
    catch (Exception &E)
    {
        ShowMessage(AnsiString(E.ClassName())+ E.Message);
    }

    if(InputData[AI]->DataType == "ABER" || InputData[AI]->DataType == "RES")
    {
     if(AberrationEffect->Enabled == true)
        AberrationEffectClick(0);
     else
        Application->MessageBox("The aberration coefficients must be computed before plotting the aberration effects", "Optics", MB_OK);
    }
}
//---------------------------------------------------------------------------
void __fastcall TOpticsAber::BatchJob_AberClick(TObject *Sender)
{
        String message;

        InputCount_BeforeBatch = InputCount;

        if(Aber_BatchFileList_Count > 0)
        {
                AberBatch_Form->AberBatch_ListBox->Clear();

                for(int k = 0; k < Aber_BatchFileList_Count; ++k)
                {
                        for(int i=1; i <= InputCount; ++i)
                                if(InputData[i] != NULL && InputData[i]->Caption == Aber_BatchFileList[k])
                                {
                                        if (InputData[i]->RichEdit1->Modified  == true)
                                        {
                                                message = InputData[i]->Caption + " has not been saved yet";

                                                Application->MessageBox(message.c_str(), "Optics", MB_OK);

                                                return;
                                        }
                                        else
                                                InputData[i]->Close();
                                }
                        AberBatch_Form->AberBatch_ListBox->Items->Add(Aber_BatchFileList[k]);
                }
        }

        AppDeactivate(0);
//        AberBatch_Form->ShowModal();
        AberBatch_Form->Show();
        AberBatch_Form->BringToFront();
}
//---------------------------------------------------------------------------

