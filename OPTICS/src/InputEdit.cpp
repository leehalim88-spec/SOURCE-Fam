//---------------------------------------------------------------------------

#include <vcl.h>
#pragma hdrstop

#include "InputEdit.h"
#include "AberMain.h"
#include "AberIO.h"
#include "AberGRA.h"
#include "ChildWin.h"
//---------------------------------------------------------------------------
#pragma package(smart_init)
#pragma resource "*.dfm"
TEditForm *EditForm;
//---------------------------------------------------------------------------
__fastcall TEditForm::TEditForm(TComponent* Owner)
        : TForm(Owner)
{
}
//---------------------------------------------------------------------------
void __fastcall TEditForm::CutClick(TObject *Sender)
{
        if(RichEdit1->SelLength > 0)
        {
                RichEdit1->CutToClipboard();
                Paste->Enabled = true;
        }
}
//---------------------------------------------------------------------------
void __fastcall TEditForm::CopyClick(TObject *Sender)
{
        if(RichEdit1->SelLength > 0)
        {
                RichEdit1->CopyToClipboard();
                Paste->Enabled = true;
        }
}
//---------------------------------------------------------------------------
void __fastcall TEditForm::PasteClick(TObject *Sender)
{
        RichEdit1->PasteFromClipboard();
}
//---------------------------------------------------------------------------
void __fastcall TEditForm::RichEdit1KeyUp(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        int i, SelStart, ToEnd, FoundAt, FoundAt1;

        if(RichEdit1->ReadOnly == true) return;


        if(RichEdit1->Modified == true)
        {
         InputData[AI]->RichEdit1->Clear();

         for(i=0; i < RichEdit1->Lines->Count; ++i)
                InputData[AI]->RichEdit1->Lines->Add(RichEdit1->Lines->Strings[i]);

         InputData[AI]->RichEdit1->SelStart = 0;

         Sort_Out_Input_Lines(InputData[AI]->RichEdit1, 0);
        }
        
        if(Key == VK_LEFT || Key == VK_UP || Key == VK_RIGHT || Key == VK_DOWN ||
           Key == VK_PRIOR || Key == VK_NEXT || Key == VK_END || Key == VK_HOME || Key == VK_CONTROL  || Key == 'F') return;

        if(Key != 191 && Key != VK_BACK && Key != VK_DELETE && Key != VK_RETURN) return;

        if(InputData[AI]->Sel_Start == 0 || (RichEdit1->SelStart < InputData[AI]->Sel_Start ||
           RichEdit1->SelStart > InputData[AI]->Sel_Start + InputData[AI]->Sel_Length))
        {
                SelStart = RichEdit1->SelStart;
                ToEnd    = RichEdit1->Text.Length() - SelStart;

                FoundAt1 = RichEdit1->FindText("\n", SelStart, ToEnd, TSearchTypes() >> stMatchCase);

//                FoundAt = RichEdit1->FindText("//", SelStart-2, FoundAt1-SelStart, TSearchTypes() >> stMatchCase);

//                if (FoundAt != -1)
//                {
//                        RichEdit1->SelStart = FoundAt;
//                        RichEdit1->SelLength = FoundAt1-FoundAt+1;
//                        RichEdit1->SelAttributes->Color = clBlue;
//                        RichEdit1->SelLength = 0;
//                        RichEdit1->SelStart = SelStart;
//                }
//                else if(   (Key == VK_BACK && (RichEdit1->Text[SelStart] == '/' || RichEdit1->Text[SelStart+1] == '/'))
//                        || (Key == VK_DELETE && RichEdit1->Text[SelStart+1] == '/') )
//                {
//                        RichEdit1->SelStart = SelStart;
//                        RichEdit1->SelLength = FoundAt1-RichEdit1->SelStart+1;
//                        RichEdit1->SelAttributes->Color = clWindowText;
//                        RichEdit1->SelLength = 0;
//                }

                if(FoundAt1 == -1)
                {
                        if(SelStart > 2)
                                FoundAt = RichEdit1->FindText("//", SelStart-2, ToEnd+2, TSearchTypes() >> stMatchCase);
                        else
                                FoundAt = RichEdit1->FindText("//", 0, ToEnd+2, TSearchTypes() >> stMatchCase);
                }
                else
                {
                        if(SelStart > 2)
                                FoundAt = RichEdit1->FindText("//", SelStart-2, FoundAt1-SelStart+1, TSearchTypes() >> stMatchCase);
                        else
                                FoundAt = RichEdit1->FindText("//", 0, FoundAt1-SelStart+1, TSearchTypes() >> stMatchCase);
                }

                if (FoundAt != -1)
                {
                        RichEdit1->SelStart = SelStart;
                        RichEdit1->SelLength = FoundAt-SelStart+1;
                        RichEdit1->SelAttributes->Color = clWindowText;
                        RichEdit1->SelLength = 0;

                        RichEdit1->SelStart = FoundAt;
                        if(FoundAt1 == -1)
                                RichEdit1->SelLength = ToEnd+2;
                        else
                                RichEdit1->SelLength = FoundAt1-FoundAt+1;
                        RichEdit1->SelAttributes->Color = clBlue;
                        RichEdit1->SelLength = 0;
                        RichEdit1->SelStart = SelStart;
                }
                else if(Key == VK_BACK)
                {
                        SelStart = RichEdit1->SelStart;
                        ToEnd    = RichEdit1->Text.Length() - SelStart;

                        if(ToEnd == 0) return;

                        if(SelStart == 0)
                        {
                                if(FoundAt1 == -1)
                                        RichEdit1->SelLength = ToEnd+2;
                                else
                                        RichEdit1->SelLength = FoundAt1-RichEdit1->SelStart+1;

                                RichEdit1->SelAttributes->Color = clWindowText;
                                RichEdit1->SelLength = 0;
                                return;
                        }

                        if(RichEdit1->Text[SelStart] == '/' || RichEdit1->Text[SelStart+1] == '/')
                        {
                                if(FoundAt1 == -1)
                                        RichEdit1->SelLength = ToEnd+2;
                                else
                                        RichEdit1->SelLength = FoundAt1-RichEdit1->SelStart+1;

                                RichEdit1->SelAttributes->Color = clWindowText;
                                RichEdit1->SelLength = 0;
                        }
                }
                else if(Key == VK_DELETE)
                {
                        SelStart = RichEdit1->SelStart;
                        ToEnd    = RichEdit1->Text.Length() - SelStart;

                        if(ToEnd == 0) return;

                        if(RichEdit1->Text[SelStart+1] == '/')
                        {
                                if(FoundAt1 == -1)
                                        RichEdit1->SelLength = ToEnd+2;
                                else
                                        RichEdit1->SelLength = FoundAt1-RichEdit1->SelStart+1;

                                RichEdit1->SelAttributes->Color = clWindowText;
                                RichEdit1->SelLength = 0;
                        }
                }
                else
                {
                        if(FoundAt1 == -1)
                                RichEdit1->SelLength = ToEnd+2;
                        else
                                RichEdit1->SelLength = FoundAt1-RichEdit1->SelStart+1;
                        RichEdit1->SelAttributes->Color = clWindowText;
                        RichEdit1->SelLength = 0;
                }






        }

/*
        if(RichEdit1->Modified == true)
        {
         InputData[AI]->RichEdit1->Clear();

         for(i=0; i < RichEdit1->Lines->Count; ++i)
                InputData[AI]->RichEdit1->Lines->Add(RichEdit1->Lines->Strings[i]);

         InputData[AI]->RichEdit1->SelStart = 0;

         Sort_Out_Input_Lines(InputData[AI]->RichEdit1, 0);
        }
*/
}
//---------------------------------------------------------------------------
void __fastcall TEditForm::CloseItemClick(TObject *Sender)
{
        Close();
}
//---------------------------------------------------------------------------
void __fastcall TEditForm::RichEdit1KeyDown(TObject *Sender, WORD &Key,
      TShiftState Shift)
{
        int StartPos, ToEnd, FoundAt, SelStart;

        if(RichEdit1->ReadOnly == true) return;
        
        if(Key == VK_LEFT || Key == VK_UP || Key == VK_RIGHT || Key == VK_DOWN ||
           Key == VK_PRIOR || Key == VK_NEXT || Key == VK_END || Key == VK_HOME || Key == VK_CONTROL) return;

        if(InputData[AI]->Error_Line != "" &&
           RichEdit1->SelStart >= InputData[AI]->Sel_Start &&
           RichEdit1->SelStart <= InputData[AI]->Sel_Start + InputData[AI]->Sel_Length)
        {
                StartPos = 0;

                ToEnd = RichEdit1->Text.Length() - StartPos;

                FoundAt = RichEdit1->FindText(InputData[AI]->Error_Line, StartPos, ToEnd, TSearchTypes() >> stMatchCase);

                if (FoundAt != -1)
                {
                        SelStart = RichEdit1->SelStart;
                        RichEdit1->SelStart = FoundAt;
                        RichEdit1->SelLength = InputData[AI]->Sel_Length;
                        RichEdit1->SelAttributes->Color = clWindowText;
                        RichEdit1->SelLength = 0;

                        InputData[AI]->Error_Line = "";
                        RichEdit1->SelStart = SelStart;
                }
        }

        if(InputData[AI]->Panel5->Visible == true)
        {
                InputData[AI]->Image1->Enabled = false;
                InputData[AI]->Image1->Transparent = true;
        }

        if(InputData[AI]->Panel6->Visible == true)
        {
                InputData[AI]->Image2->Visible = false;
                InputData[AI]->Image2->Transparent = true;
        }

        InputData[AI]->RichEdit2->Enabled = false;
}
//---------------------------------------------------------------------------

