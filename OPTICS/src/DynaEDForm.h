//---------------------------------------------------------------------------
#ifndef DynaEDFormH
#define DynaEDFormH

#include <Classes.hpp>
#include <Controls.hpp>
#include <StdCtrls.hpp>
#include <Forms.hpp>
#include <Buttons.hpp>
#include <ExtCtrls.hpp>

class TNewEDForm : public TForm
{
    private:
        TLabel    *title;
        TComboBox *OrderBox;
        TEdit     *Vol[51];
        TButton   *OKButton, *CloseButton;

    public:
        int     EleNum, H13;
        double* vele;

        virtual __fastcall TNewEDForm(TComponent* Owner, int Count);

        void __fastcall Vol_01KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_02KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_03KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_04KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_05KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_06KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_07KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_08KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_09KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_10KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_11KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_12KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_13KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_14KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_15KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_16KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_17KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_18KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_19KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_20KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_21KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_22KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_23KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_24KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_25KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_26KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_27KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_28KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_29KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_30KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_31KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_32KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_33KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_34KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_35KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_36KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_37KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_38KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_39KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_40KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_41KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_42KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_43KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_44KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_45KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_46KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_47KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_48KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_49KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall Vol_50KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);

        void __fastcall OKButtonClick(TObject *Sender);
        void __fastcall CloseButtonClick(TObject * Sender);
};
//---------------------------------------------------------------------------
extern PACKAGE TNewEDForm *ElensDefForm;
//---------------------------------------------------------------------------
#endif
