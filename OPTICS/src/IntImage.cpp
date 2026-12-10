//---------------------------------------------------------------------------
#include <vcl.h>
#include <stdio.h>
#pragma hdrstop

#include "AberMain.h"
#include "AberIO.h"
#include "IntImage.h"

//---------------------------------------------------------------------------
#pragma package(smart_init)
TNewImageForm *IntImageForm;

__fastcall TNewImageForm::TNewImageForm(TComponent* Owner, int Count)
    : TForm(Owner, 1)
{
    int i;
    char zi[30];

    TBorderIcons tempBI = BorderIcons;
    tempBI >> biMaximize >> biMinimize;
    BorderIcons = tempBI;
    BorderStyle = bsDialog;
    AutoScroll = true;

    //  set properties for the dynamic form

    Height = (int)(180.0*ratio_h);
    Width  = (int)(450.0*ratio_w);
    Position = poScreenCenter;
    Caption = "The Found Image Planes";

    L_Image          = new TLabel(this);
    L_Image->Parent  = this;
    L_Image->Top     = (int)(10*ratio_h);
    L_Image->Left    = (int)(10*ratio_w);
    L_Image->Caption = "The found image plane(s) are located at Zi (mm): ";

    for(i=1; i <= InputData[AI]->focus.mcr; ++i)
    {
        E_Image[i]           = new TEdit(this);
        E_Image[i]->Parent   = this;
        E_Image[i]->Top      = (int)(30*ratio_h);
        E_Image[i]->Left     = (int)((15 + (i-1)*60)*ratio_w);
        E_Image[i]->Width    = (int)(60*ratio_w);

        sprintf(zi, "%10.5lf", InputData[AI]->focus.zcr[i]*1.e3);
        E_Image[i]->Text     = zi;

        E_Image[i]->ReadOnly = true;
    }

    L_ImageBox          = new TLabel(this);
    L_ImageBox->Parent  = this;
    L_ImageBox->Top     = (int)(62*ratio_h);
    L_ImageBox->Left    = (int)(10*ratio_w);
    if(Count == 1)
        L_ImageBox->Caption = "Compute aberrations at final image plane Zi (mm): ";
    else
    {
        if(Count == 2) L_ImageBox->Caption = "The actual number of intermediate images is less than the required";
        if(Count == 3) L_ImageBox->Caption = "The actual number of intermediate images is greater than the required";
    }

    if(Count == 1)
    {
        ImageBox         = new TComboBox(this);
        ImageBox->Parent = this;
        ImageBox->Style  = csDropDownList;
        ImageBox->Top    = (int)(60*ratio_h);
        ImageBox->Left   = (int)((30+L_ImageBox->Width)*ratio_w);
        ImageBox->Width  = (int)(80*ratio_w);

        for(i=1; i <= InputData[AI]->focus.mcr; ++i)
        {
                sprintf(zi, "%10.5lf", InputData[AI]->focus.zcr[i]*1.e3);
                ImageBox->Items->Add(zi);
        }
    }

    OKButton          = new TButton(this);
    OKButton->Parent  = this;
    OKButton->Top     = Height-(int)(60*ratio_h);
    OKButton->Left    = (Width-(int)(OKButton->Width*ratio_w))/2;
    OKButton->Caption = "OK";

    if(Count == 1)
    ImageBox->OnClick = ImageBoxClick;

    OKButton->OnClick = OKButtonClick;
}
//---------------------------------------------------------------------------
void __fastcall TNewImageForm::ImageBoxClick(TObject * Sender)
{
    int i;

    for(i=1; i <= InputData[AI]->focus.mcr; ++i)
        if(E_Image[i]->Text == ImageBox->Text)
        {
                InputData[AI]->focus.mcr_new = i;
                InputData[AI]->focus.zia = InputData[AI]->focus.zcr[InputData[AI]->focus.mcr_new];
                break;
        }
}
//---------------------------------------------------------------------------
void __fastcall TNewImageForm::OKButtonClick(TObject *Sender)
{
   Close();
}
