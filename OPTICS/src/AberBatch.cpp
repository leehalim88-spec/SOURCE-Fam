//---------------------------------------------------------------------------

//#include <vcl.h>
#include <vcl\Printers.hpp>
#include <stdio.h>
#include <stdlib.h>

#include "AberMain.h"
#include "ChildWin.h"
#include "AberIO.h"
#include "AberGRA.h"
#include "AberBatch.h"
//---------------------------------------------------------------------------
#pragma hdrstop
//#pragma package(smart_init)
#pragma resource "*.dfm"
TAberBatch_Form *AberBatch_Form;
//---------------------------------------------------------------------------
__fastcall TAberBatch_Form::TAberBatch_Form(TComponent* Owner)
        : TForm(Owner)
{
}
//---------------------------------------------------------------------------
void __fastcall TAberBatch_Form::AddColumn_ButtonClick(TObject *Sender)
{
        int k, pass;
        String message;

        try
        {
                pass = 1;
                if (AberBatch_OpenDialog->Execute())
                {
                        for(k=1; k <= OpticsAber->InputCount_BeforeBatch; ++k)
                                if(InputData[k] == NULL) continue;
                                else if(AberBatch_OpenDialog->FileName == InputData[k]->Caption)
                                {
                                        pass = 0;

                                        message = AberBatch_OpenDialog->FileName + " already opened before Batch Job mode activated";

                                        Application->MessageBox(message.c_str(), "Optics", MB_OK);
                                }

                        if(pass == 0) return;

                        for(k=0; k < AberBatch_ListBox->Items->Count; ++k)
                                if(AberBatch_OpenDialog->FileName == AberBatch_ListBox->Items->Strings[k])
                                {
                                        pass = 0;

                                        message = AberBatch_OpenDialog->FileName + " already added";

                                        Application->MessageBox(message.c_str(), "Optics", MB_OK);
                                }

                        if(pass == 0) return;

                        AberBatch_ListBox->Items->Add(AberBatch_OpenDialog->FileName);
                }
        }
        catch (Exception &E)
        {
                ShowMessage(AnsiString(E.ClassName())+ E.Message);
        }

        Run_Button->Enabled = false;
}
//---------------------------------------------------------------------------
void __fastcall TAberBatch_Form::RemoveColumn_ButtonClick(
      TObject *Sender)
{
        try
        {
                for(int k=0; k < AberBatch_ListBox->Items->Count; ++k)
                        if(AberBatch_ListBox->Selected[k])
                        AberBatch_ListBox->Items->Delete(k);
        }
        catch (Exception &E)
        {
                ShowMessage(AnsiString(E.ClassName())+ E.Message);
        }

}
//---------------------------------------------------------------------------
void __fastcall TAberBatch_Form::Run_ButtonClick(TObject *Sender)
{
        int pass = 0, length;
        String display_file_name;

        for(int k=0; k < AberBatch_ListBox->Items->Count; ++k)
        {
                if(AberBatch_ListBox->Items->Strings[k].Pos("...Done")) continue;

                OpticsAber->InputFileName = AberBatch_ListBox->Items->Strings[k];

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

                if(OpticsAber->InputType == "ABER")
                {
                        OpticsAber->Aber_BatchFileList_Count = AberBatch_ListBox->Items->Count;
                        OpticsAber->Aber_BatchFocusFail = 0;

                        OpticsAber->BeamFocus->Enabled  = true;
                        OpticsAber->UpTo3rdOrder->Enabled = false;
                        OpticsAber->AberrationEffect->Enabled = false;

                        InputData[OpticsAber->InputCount]->Panel5->Visible = true;
                        InputData[OpticsAber->InputCount]->ScrollBox1->Visible = true;
                        InputData[OpticsAber->InputCount]->Panel1->Visible = true;
                        InputData[OpticsAber->InputCount]->ListBox1->Visible = true;

                        OpticsAber->ColumnConfigurationClick(0);

                        InputData[OpticsAber->InputCount]->Panel5->Caption = "Column Configuration";

                        OpticsAber->AutoFocusClick(0);

                        if(OpticsAber->Aber_BatchFocusFail == 1)
                        {
                                AberBatch_ListBox->Items->Strings[k] = display_file_name + "      ...AutoFocus Fail";
                                continue;
                        }

                        OpticsAber->UpTo3rdOrder->Enabled = true;
                        OpticsAber->UpTo3rdOrderClick(0);
                        OpticsAber->AberrationEffect->Enabled = true;
                }


                InputData[OpticsAber->InputCount]->DataType = "";
                InputData[OpticsAber->InputCount]->Close();

                AberBatch_ListBox->Items->Strings[k] = display_file_name + "         ...Done";
                AberBatch_ListBox->Update();


                OpticsAber->BeamFocus->Enabled  = false;
                OpticsAber->Aberrations->Enabled = false;
        }
}
//---------------------------------------------------------------------------
void __fastcall TAberBatch_Form::Close_ButtonClick(TObject *Sender)
{
        RunClick = 0;
        //  save the list

        for(int k=0; k < AberBatch_ListBox->Items->Count; ++k)
                OpticsAber->Aber_BatchFileList[k] = AberBatch_ListBox->Items->Strings[k];

        OpticsAber->Aber_BatchFileList_Count = AberBatch_ListBox->Items->Count;

        Close();
        Application->Restore();
}
//---------------------------------------------------------------------------
void __fastcall TAberBatch_Form::ClearAll_ButtonClick(TObject *Sender)
{
        AberBatch_ListBox->Clear();
}
//---------------------------------------------------------------------------
void __fastcall TAberBatch_Form::Check_ButtonClick(TObject *Sender)
{
        int pass = 0, length;
        int FS = 0;

        RunClick = 1;

        Set_Valid_Keywords();

        try
        {
          for(int k=0; k < AberBatch_ListBox->Items->Count; ++k)
          {
                OpticsAber->InputFileName = AberBatch_ListBox->Items->Strings[k];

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
                if(OpticsAber->InputType == "ABER")
                {
                        OpticsAber->BeamFocus->Enabled  = true;

                        InputData[OpticsAber->InputCount]->Panel5->Visible = true;
                        InputData[OpticsAber->InputCount]->ScrollBox1->Visible = true;
                        InputData[OpticsAber->InputCount]->Panel1->Visible = true;
                        InputData[OpticsAber->InputCount]->ListBox1->Visible = true;

                        if( InputData[OpticsAber->InputCount]->FocusStatus == "" ) OpticsAber->PreSetup();

                        InputData[OpticsAber->InputCount]->Create_Dynamic_Image1();
                        Plot_Column_Configuration(InputData[OpticsAber->InputCount]->Image1, "Column Configuration", 12, 1, FS);

                        InputData[OpticsAber->InputCount]->Panel1->Caption = "COLUMN";

                        InputData[OpticsAber->InputCount]->Panel5->Caption = "Column Configuration";
                }
                else
                {
                        throw Exception(": This is not a valid column data file");
                }


                InputData[OpticsAber->InputCount]->DataType = "";
                InputData[OpticsAber->InputCount]->Close();

                AberBatch_ListBox->Items->Strings[k] = OpticsAber->InputFileName + "      ...Checked";
                AberBatch_ListBox->Update();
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
void __fastcall TAberBatch_Form::FormClose(TObject *Sender,
      TCloseAction &Action)
{
        RunClick = 0;
        //  save the list

        for(int k=0; k < AberBatch_ListBox->Items->Count; ++k)
                OpticsAber->Aber_BatchFileList[k] = AberBatch_ListBox->Items->Strings[k];

        OpticsAber->Aber_BatchFileList_Count = AberBatch_ListBox->Items->Count;

        Application->Restore();
}
//---------------------------------------------------------------------------

