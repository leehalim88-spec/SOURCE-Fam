//---------------------------------------------------------------------------

//#include <vcl.h>
#include <vcl\Printers.hpp>
#include <stdio.h>
#include <stdlib.h>

#include "AberMain.h"
#include "ChildWin.h"
#include "AberIO.h"
#include "AberGRA.h"
#include "FeildBatch.h"
//---------------------------------------------------------------------------
#pragma hdrstop
//#pragma package(smart_init)
#pragma resource "*.dfm"
TFieldBatch_Form *FieldBatch_Form;
//---------------------------------------------------------------------------
__fastcall TFieldBatch_Form::TFieldBatch_Form(TComponent* Owner)
        : TForm(Owner)
{
}
//---------------------------------------------------------------------------
void __fastcall TFieldBatch_Form::AddElement_ButtonClick(TObject *Sender)
{
        int k, pass;
        String message;

        try
        {
                pass = 1;
                if (FieldBatch_OpenDialog->Execute())
                {
                        for(k=1; k <= OpticsAber->InputCount_BeforeBatch; ++k)
                                if(InputData[k] == NULL) continue;
                                else if(FieldBatch_OpenDialog->FileName == InputData[k]->Caption)
                                {
                                        pass = 0;

                                        message = FieldBatch_OpenDialog->FileName + " already opened before Batch Job mode activated";

                                        Application->MessageBox(message.c_str(), "Optics", MB_OK);
                                }

                        if(pass == 0) return;

                        for(k=0; k < FieldBatch_ListBox->Items->Count; ++k)
                                if(FieldBatch_OpenDialog->FileName == FieldBatch_ListBox->Items->Strings[k])
                                {
                                        pass = 0;

                                        message = FieldBatch_OpenDialog->FileName + " already added";

                                        Application->MessageBox(message.c_str(), "Optics", MB_OK);
                                }

                        if(pass == 0) return;

                        FieldBatch_ListBox->Items->Add(FieldBatch_OpenDialog->FileName);
                }
        }
        catch (Exception &E)
        {
                ShowMessage(AnsiString(E.ClassName())+ E.Message);
        }

        Run_Button->Enabled = false;
}
//---------------------------------------------------------------------------
void __fastcall TFieldBatch_Form::RemoveElement_ButtonClick(TObject *Sender)
{
        try
        {
                for(int k=0; k < FieldBatch_ListBox->Items->Count; ++k)
                        if(FieldBatch_ListBox->Selected[k])
                        FieldBatch_ListBox->Items->Delete(k);
        }
        catch (Exception &E)
        {
                ShowMessage(AnsiString(E.ClassName())+ E.Message);
        }

}
//---------------------------------------------------------------------------
void __fastcall TFieldBatch_Form::Run_ButtonClick(TObject *Sender)
{
        int pass = 0, length;
        String display_file_name;

        for(int k=0; k < FieldBatch_ListBox->Items->Count; ++k)
        {
                if(FieldBatch_ListBox->Items->Strings[k].Pos("...Done")) continue;

                OpticsAber->InputFileName = FieldBatch_ListBox->Items->Strings[k];

                if(OpticsAber->InputFileName.Pos("...Checked"))
                {
                        length = OpticsAber->InputFileName.Length();
                        OpticsAber->InputFileName = OpticsAber->InputFileName.Delete(length-15, 16);
                }

                display_file_name = OpticsAber->InputFileName;

                OpticsAber->CreateMDIChild(OpticsAber->InputFileName, &pass);

                if(InputData[OpticsAber->InputCount]->RichEdit1->Lines->Count > 0) InputData[OpticsAber->InputCount]->RichEdit1->Clear();

                InputData[OpticsAber->InputCount]->RichEdit1->Lines->LoadFromFile(OpticsAber->InputFileName);

                Sort_Out_Input_Lines(InputData[OpticsAber->InputCount]->RichEdit1, 1);

                InputData[OpticsAber->InputCount]->RichEdit1->Modified = false;

                OpticsAber->Find_Input_File_Type(InputData[OpticsAber->InputCount]->RichEdit1);

                InputData[OpticsAber->InputCount]->DataType = OpticsAber->InputType;

                //  start field computation

                InputData[OpticsAber->InputCount]->Panel3->Caption = OpticsAber->InputFileName;
                InputData[OpticsAber->InputCount]->Panel3->Visible = true;

                for(int i=0; i < InputData[OpticsAber->InputCount]->RichEdit1->Lines->Count; ++i)
                        InputData[OpticsAber->InputCount]->mesh.data_line[i] = Trim(InputData[OpticsAber->InputCount]->RichEdit1->Lines->Strings[i]).c_str();

                InputData[OpticsAber->InputCount]->mesh.data_line_count = InputData[OpticsAber->InputCount]->RichEdit1->Lines->Count;

                if(OpticsAber->InputType == "FEM")
                {
                        OpticsAber->Mesh->Enabled  = true;
                        InputData[OpticsAber->InputCount]->mesh.type = "coarse";

                        OpticsAber->FieldComputationClick(0);

                        InputData[OpticsAber->InputCount]->cct_present =
                        InputData[OpticsAber->InputCount]->mesh.inc == "Lens Coil" ||
                        InputData[OpticsAber->InputCount]->mesh.inc == "Lens Circuit" ||
                        InputData[OpticsAber->InputCount]->mesh.inc == "Lens Saturation";

                        InputData[OpticsAber->InputCount]->LensDef = InputData[OpticsAber->InputCount]->mesh.inc.c_str();

                        if(InputData[OpticsAber->InputCount]->mesh.inc == "Lens Electrode")
                        {
                                OpticsAber->ELens->Enabled = true;
                                OpticsAber->MLens->Enabled = false;
                                OpticsAber->EDef->Enabled = false;
                                OpticsAber->MDef->Enabled = false;
                                OpticsAber->ELensClick(0);
                        }
                        else if(InputData[OpticsAber->InputCount]->mesh.inc == "Def Electrode")
                        {
                                OpticsAber->ELens->Enabled = false;
                                OpticsAber->MLens->Enabled = false;
                                OpticsAber->EDef->Enabled = true;
                                OpticsAber->MDef->Enabled = false;
                                OpticsAber->EDefClick(0);
                        }
                        else if(InputData[OpticsAber->InputCount]->mesh.inc == "Def Coil" || InputData[OpticsAber->InputCount]->mesh.inc == "Def Coil-Fe")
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

                        InputData[OpticsAber->InputCount]->Panel1->Caption = "FEM";


                        InputData[OpticsAber->InputCount]->Panel5->Visible = true;
                        InputData[OpticsAber->InputCount]->Panel5->Caption = "Mesh Layout";
                }
                else if(OpticsAber->InputType == "BIO")
                {
                        OpticsAber->FieldComputationClick(0);

                        OpticsAber->ELens->Enabled = false;
                        OpticsAber->MLens->Enabled = false;
                        OpticsAber->EDef->Enabled = false;
                        OpticsAber->MDef->Enabled = true;
                        OpticsAber->MDefClick(0);

                        InputData[OpticsAber->InputCount]->Panel1->Caption = "BIO";

                        InputData[OpticsAber->InputCount]->Panel5->Visible = true;
                        InputData[OpticsAber->InputCount]->Panel5->Caption = "Diagram of Magnetic Deflection Coil";
                }
                else if(OpticsAber->InputType == "CDM")
                {
                        OpticsAber->FieldComputationClick(0);

                        OpticsAber->ELens->Enabled = false;
                        OpticsAber->MLens->Enabled = false;
                        OpticsAber->EDef->Enabled = true;
                        OpticsAber->MDef->Enabled = false;
                        OpticsAber->EDefClick(0);

                        InputData[OpticsAber->InputCount]->Panel1->Caption = "CDM";

                        InputData[OpticsAber->InputCount]->Panel5->Visible = true;
                        InputData[OpticsAber->InputCount]->Panel5->Caption = "Diagram of Electrostatic Deflector";
                }


                InputData[OpticsAber->InputCount]->DataType = "";
                InputData[OpticsAber->InputCount]->Close();

                FieldBatch_ListBox->Items->Strings[k] = display_file_name + "         ...Done";
                FieldBatch_ListBox->Update();


                OpticsAber->ELens->Enabled = false;
                OpticsAber->MLens->Enabled = false;
                OpticsAber->EDef->Enabled = false;
                OpticsAber->MDef->Enabled = false;

        }
}
//---------------------------------------------------------------------------
void __fastcall TFieldBatch_Form::Close_ButtonClick(TObject *Sender)
{
        //  save the list

        for(int k=0; k < FieldBatch_ListBox->Items->Count; ++k)
                OpticsAber->BatchFileList[k] = FieldBatch_ListBox->Items->Strings[k];

        OpticsAber->BatchFileList_Count = FieldBatch_ListBox->Items->Count;

        Close();
        Application->Restore();
}
//---------------------------------------------------------------------------

void __fastcall TFieldBatch_Form::ClearAll_ButtonClick(TObject *Sender)
{
        FieldBatch_ListBox->Clear();
}
//---------------------------------------------------------------------------
void __fastcall TFieldBatch_Form::Check_ButtonClick(TObject *Sender)
{
        int pass = 0, length;

        int FS = 0;

        try
        {
          for(int k=0; k < FieldBatch_ListBox->Items->Count; ++k)
          {
                OpticsAber->InputFileName = FieldBatch_ListBox->Items->Strings[k];

                if(OpticsAber->InputFileName.Pos("..."))
                {
                        length = OpticsAber->InputFileName.Length();
                        OpticsAber->InputFileName = OpticsAber->InputFileName.Delete(length-15, 16);
                }

                OpticsAber->CreateMDIChild(OpticsAber->InputFileName, &pass);

                if(InputData[OpticsAber->InputCount]->RichEdit1->Lines->Count > 0) InputData[OpticsAber->InputCount]->RichEdit1->Clear();

                InputData[OpticsAber->InputCount]->RichEdit1->Lines->LoadFromFile(OpticsAber->InputFileName);

                Sort_Out_Input_Lines(InputData[OpticsAber->InputCount]->RichEdit1, 1);

                InputData[OpticsAber->InputCount]->RichEdit1->Modified = false;

                OpticsAber->Find_Input_File_Type(InputData[OpticsAber->InputCount]->RichEdit1);

                InputData[OpticsAber->InputCount]->DataType = OpticsAber->InputType;

                //  start field computation

                InputData[OpticsAber->InputCount]->Panel3->Caption = OpticsAber->InputFileName;
                InputData[OpticsAber->InputCount]->Panel3->Visible = true;

                for(int i=0; i < InputData[OpticsAber->InputCount]->RichEdit1->Lines->Count; ++i)
                        InputData[OpticsAber->InputCount]->mesh.data_line[i] = Trim(InputData[OpticsAber->InputCount]->RichEdit1->Lines->Strings[i]).c_str();

                InputData[OpticsAber->InputCount]->mesh.data_line_count = InputData[OpticsAber->InputCount]->RichEdit1->Lines->Count;

                InputData[OpticsAber->InputCount]->Create_Dynamic_Image1();
                if(OpticsAber->InputType == "FEM")
                {
                        OpticsAber->Mesh->Enabled  = true;
                        InputData[OpticsAber->InputCount]->mesh.type = "coarse";
                        InputData[OpticsAber->InputCount]->Panel1->Caption = "FEM";

                        InputData[OpticsAber->InputCount]->Panel5->Visible = true;
                        InputData[OpticsAber->InputCount]->Panel5->Caption = "Mesh Layout";

                        Plot_FEM_Mesh(InputData[OpticsAber->InputCount]->Image1, 1, 0);
                }
                else if(OpticsAber->InputType == "BIO")
                {
                        InputData[OpticsAber->InputCount]->Panel1->Caption = "BIO";

                        InputData[OpticsAber->InputCount]->Panel5->Visible = true;
                        InputData[OpticsAber->InputCount]->Panel5->Caption = "Diagram of Magnetic Deflection Coil";

                        Plot_BIO_Deflector(InputData[OpticsAber->InputCount]->Image1, 1, FS);
                }
                else if(OpticsAber->InputType == "CDM")
                {
                        InputData[OpticsAber->InputCount]->Panel1->Caption = "CDM";

                        InputData[OpticsAber->InputCount]->Panel5->Visible = true;
                        InputData[OpticsAber->InputCount]->Panel5->Caption = "Diagram of Electrostatic Deflector";

                        Plot_CDM_Deflector(InputData[OpticsAber->InputCount]->Image1, 1, FS);
                }
                else
                {
                        Set_Valid_Keywords();
                        throw Exception(": This is not a valid field data file");
                }


                InputData[OpticsAber->InputCount]->DataType = "";
                InputData[OpticsAber->InputCount]->Close();

                FieldBatch_ListBox->Items->Strings[k] = OpticsAber->InputFileName + "      ...Checked";
                FieldBatch_ListBox->Update();


                OpticsAber->ELens->Enabled = false;
                OpticsAber->MLens->Enabled = false;
                OpticsAber->EDef->Enabled = false;
                OpticsAber->MDef->Enabled = false;

          }

          Run_Button->Enabled = true;
          OpticsAber->InputCount = OpticsAber->InputCount_BeforeBatch;
        }
        catch (Exception &E)
        {
                ShowMessage(AnsiString(E.ClassName())+ E.Message);
        }
}
//---------------------------------------------------------------------------
void __fastcall TFieldBatch_Form::FormClose(TObject *Sender,
      TCloseAction &Action)
{
        //  save the list

        for(int k=0; k < FieldBatch_ListBox->Items->Count; ++k)
                OpticsAber->BatchFileList[k] = FieldBatch_ListBox->Items->Strings[k];

        OpticsAber->BatchFileList_Count = FieldBatch_ListBox->Items->Count;

        Application->Restore();
}
//---------------------------------------------------------------------------

