//---------------------------------------------------------------------------
#ifndef DynaFormH
#define DynaFormH

#include <Classes.hpp>
#include <Controls.hpp>
#include <StdCtrls.hpp>
#include <Forms.hpp>
#include <Buttons.hpp>
#include <ExtCtrls.hpp>

class TNewForm : public TForm
{
    private:
        TLabel    *L_MinPot, *L_MaxPot, *SectionNum, *PotValues, *PotValue1, *PotValue2, *PotValue3, *sec_ref[6];
        TComboBox *SectionBox;
        TEdit     *MinPot, *MaxPot, *PotIni[6], *PotFin[6], *PotStep[6];
        TButton   *OKButton, *CloseButton;

    public:
        virtual __fastcall TNewForm(TComponent* Owner, int Count);
        void __fastcall PotIni_01KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall PotFin_01KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall PotStep_01KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall PotIni_02KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall PotFin_02KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall PotStep_02KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall PotIni_03KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall PotFin_03KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall PotStep_03KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall PotIni_04KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall PotFin_04KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall PotStep_04KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall PotIni_05KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall PotFin_05KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);
        void __fastcall PotStep_05KeyDown(TObject *Sender, WORD &Key, TShiftState Shift);

        void __fastcall SectionBoxClick(TObject * Sender);
        void __fastcall Set_Ini_Final_Step();
        void __fastcall OKButtonClick(TObject *Sender);
        void __fastcall CloseButtonClick(TObject * Sender);
};
//---------------------------------------------------------------------------
extern PACKAGE TNewForm *EquiPotForm;
//---------------------------------------------------------------------------
#endif
