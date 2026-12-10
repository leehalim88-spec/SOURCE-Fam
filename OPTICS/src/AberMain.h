//----------------------------------------------------------------------------
#ifndef AberMainH
#define AberMainH
#include <Buttons.hpp>
#include <Classes.hpp>
#include <ComCtrls.hpp>
#include <Controls.hpp>
#include <Dialogs.hpp>
#include <ExtCtrls.hpp>
#include <Menus.hpp>
#include <StdCtrls.hpp>

//----------------------------------------------------------------------------
#include <clipbrd.hpp>
#include <ComCtrls.hpp>
#include <ExtCtrls.hpp>
#include <Messages.hpp>
#include <Buttons.hpp>
#include <Dialogs.hpp>
#include <StdCtrls.hpp>
#include <Menus.hpp>
#include <Controls.hpp>
#include <Forms.hpp>
#include <Graphics.hpp>
#include <Classes.hpp>
#include <SysUtils.hpp>
#include <Windows.hpp>
#include <System.hpp>

#include <iostream>
#include <string>
#include <complex>
using namespace std;
typedef complex<double> Complex;

//----------------------------------------------------------------------------
class TOpticsAber : public TForm
{
__published:
	TMainMenu *MainMenu1;
    TMenuItem *File;
	TMenuItem *FileNewItem;
	TMenuItem *FileOpenItem;
	TMenuItem *FileCloseItem;
	TMenuItem *Window1;
	TMenuItem *Help1;
	TMenuItem *N1;
	TMenuItem *FileExitItem;
	TMenuItem *WindowCascadeItem;
	TMenuItem *WindowTileItem;
	TMenuItem *WindowArrangeItem;
	TMenuItem *HelpAboutItem;
	TOpenDialog *OpenDialog;
	TMenuItem *FileSaveItem;
	TMenuItem *FileSaveAsItem;
	TMenuItem *Edit1;
	TMenuItem *CutItem;
	TMenuItem *CopyItem;
	TMenuItem *PasteItem;
	TMenuItem *WindowMinimizeItem;
	TPanel *SpeedPanel;
	TSpeedButton *OpenBtn;
	TSpeedButton *SaveBtn;
	TSpeedButton *CutBtn;
	TSpeedButton *CopyBtn;
	TSpeedButton *PasteBtn;
	TSpeedButton *ExitBtn;
	TStatusBar *StatusBar;
    TSaveDialog *SaveDialog;
    TMenuItem *N2;
    TMenuItem *EditUndo;
    TMenuItem *SelectAll;
    TMenuItem *N3;
    TMenuItem *BeamFocus;
    TMenuItem *AutoFocus;
    TMenuItem *ManualFocus;
    TMenuItem *Aberrations;
    TMenuItem *UpTo3rdOrder;
    TMenuItem *UpTo5thOrder;
    TMenuItem *Plot;
    TMenuItem *MLensField;
    TMenuItem *ELensField;
    TMenuItem *FocusRays;
    TMenuItem *MainDefField;
    TMenuItem *SubDefField;
    TMenuItem *TertDefField;
    TMenuItem *MainDefRay;
    TMenuItem *SubDefRay;
    TMenuItem *TertDefRay;
    TMenuItem *AberrationEffect;
    TMenuItem *N4;
    TMenuItem *N5;
    TMenuItem *FilePrintItem;
    TMenuItem *N6;
    TPrintDialog *PrintDialog;
    TSpeedButton *PrintBtn;
    TRichEdit *RichEditSel;
    TMenuItem *FieldComputation;
    TMenuItem *MLens;
    TMenuItem *ELens;
    TMenuItem *MDef;
    TMenuItem *EDef;
    TMenuItem *Mesh;
    TMenuItem *N7;
    TMenuItem *CoarseMesh;
    TMenuItem *FineMesh;
    TMenuItem *EquiPotLine;
    TMenuItem *N8;
    TMenuItem *ColumnConfiguration;
    TMenuItem *N9;
        TMenuItem *N10;
        TMenuItem *MagDC;
        TMenuItem *N11;
        TMenuItem *EleDP;
        TSpeedButton *NewBtn;
        TPanel *Panel7;
        TSpeedButton *CoarseMesh_Button;
        TSpeedButton *FineMesh_Button;
        TSpeedButton *MagDefYoke_Button;
        TSpeedButton *EleDef_Button;
        TSpeedButton *ShowAxf_Button;
        TSpeedButton *ShowPot_Button;
        TPanel *Panel12;
        TPanel *Panel13;
        TSpeedButton *ShowCct_Button;
        TSpeedButton *FieldRun_Button;
        TMenuItem *BatchJobMode;
        TMenuItem *BatchJob_Field;
        TMenuItem *N12;
        TMenuItem *BatchJob_Aber;
        TSpeedButton *Column_SpeedButton;
        TSpeedButton *AF_SpeedButton;
        TSpeedButton *ELF_SpeedButton;
        TSpeedButton *MLF_SpeedButton;
        TSpeedButton *MDF_SpeedButton;
        TSpeedButton *SDF_SpeedButton;
        TSpeedButton *TDF_SpeedButton;
        TSpeedButton *FR_SpeedButton;
        TSpeedButton *MDR_SpeedButton;
        TSpeedButton *MF_SpeedButton;
        TSpeedButton *SDR_SpeedButton;
        TSpeedButton *TDR_SpeedButton;
        TSpeedButton *AB_Effect_SpeedButton;
        TSpeedButton *Aberration_SpeedButton;
	void __fastcall FormCreate(TObject *Sender);
	void __fastcall FileNewItemClick(TObject *Sender);
	void __fastcall WindowCascadeItemClick(TObject *Sender);
	void __fastcall UpdateMenuItems(TObject *Sender);
        void __fastcall UpdateOpticsMenu(int id);
	void __fastcall WindowTileItemClick(TObject *Sender);
	void __fastcall WindowArrangeItemClick(TObject *Sender);
	void __fastcall FileCloseItemClick(TObject *Sender);
	void __fastcall FileOpenItemClick(TObject *Sender);
	void __fastcall FileExitItemClick(TObject *Sender);
	void __fastcall FileSaveItemClick(TObject *Sender);
	void __fastcall FileSaveAsItemClick(TObject *Sender);
	void __fastcall CutItemClick(TObject *Sender);
	void __fastcall CopyItemClick(TObject *Sender);
	void __fastcall PasteItemClick(TObject *Sender);
	void __fastcall WindowMinimizeItemClick(TObject *Sender);
	void __fastcall FormDestroy(TObject *Sender);

	void __fastcall HelpAboutItemClick(TObject *Sender);

    void __fastcall EditUndoClick(TObject *Sender);
    void __fastcall SelectAllClick(TObject *Sender);
    void __fastcall AutoFocusClick(TObject *Sender);


    void __fastcall ELensFieldClick(TObject *Sender);
    void __fastcall MLensFieldClick(TObject *Sender);
    void __fastcall FocusRaysClick(TObject *Sender);

    void __fastcall ManualFocusClick(TObject *Sender);
    void __fastcall UpTo3rdOrderClick(TObject *Sender);
    void __fastcall MainDefFieldClick(TObject *Sender);
    void __fastcall SubDefFieldClick(TObject *Sender);
    void __fastcall TertDefFieldClick(TObject *Sender);
    void __fastcall MainDefRayClick(TObject *Sender);
    void __fastcall SubDefRayClick(TObject *Sender);
    void __fastcall TertDefRayClick(TObject *Sender);
    void __fastcall AberrationEffectClick(TObject *Sender);
    void __fastcall FilePrintItemClick(TObject *Sender);


    void __fastcall CoarseMeshClick(TObject *Sender);
    void __fastcall FineMeshClick(TObject *Sender);
    void __fastcall ELensClick(TObject *Sender);
    void __fastcall MLensClick(TObject *Sender);
    void __fastcall MDefClick(TObject *Sender);
    void __fastcall EDefClick(TObject *Sender);



    void __fastcall EquiPotLineClick(TObject *Sender);

    void __fastcall ColumnConfigurationClick(TObject *Sender);
        void __fastcall FieldComputationClick(TObject *Sender);
        void __fastcall BeamFocusClick(TObject *Sender);
        void __fastcall MagDCClick(TObject *Sender);
        void __fastcall EleDPClick(TObject *Sender);
        void __fastcall FormClose(TObject *Sender, TCloseAction &Action);
        void __fastcall ShowAxf_ButtonClick(TObject *Sender);
        void __fastcall ShowPot_ButtonClick(TObject *Sender);
        void __fastcall BatchJob_FieldClick(TObject *Sender);
        void __fastcall FieldRun_ButtonClick(TObject *Sender);
        void __fastcall ShowCct_ButtonClick(TObject *Sender);
        void __fastcall Column_SpeedButtonClick(TObject *Sender);
        void __fastcall AF_SpeedButtonClick(TObject *Sender);
        void __fastcall MF_SpeedButtonClick(TObject *Sender);
        void __fastcall Aberration_SpeedButtonClick(TObject *Sender);
        void __fastcall ELF_SpeedButtonClick(TObject *Sender);
        void __fastcall MLF_SpeedButtonClick(TObject *Sender);
        void __fastcall MDF_SpeedButtonClick(TObject *Sender);
        void __fastcall SDF_SpeedButtonClick(TObject *Sender);
        void __fastcall TDF_SpeedButtonClick(TObject *Sender);
        void __fastcall FR_SpeedButtonClick(TObject *Sender);
        void __fastcall MDR_SpeedButtonClick(TObject *Sender);
        void __fastcall SDR_SpeedButtonClick(TObject *Sender);
        void __fastcall TDR_SpeedButtonClick(TObject *Sender);
        void __fastcall AB_Effect_SpeedButtonClick(TObject *Sender);
        void __fastcall BatchJob_AberClick(TObject *Sender);
private:
	void __fastcall ShowHint(TObject *Sender);
        int Valid_Field_Data;

public:
    int InputCount, InputCount_BeforeBatch, BatchFileList_Count, Aber_BatchFileList_Count, Aber_BatchFocusFail;
    String BatchFileList[200], Aber_BatchFileList[200], Aber_FocusMessage;

    void __fastcall CreateMDIChild(const String Name, int *pass);


    String InputType, InputFileName, OutputFileName;

    int __fastcall FindIndexOfActiveFile();

    void __fastcall Find_Input_File_Type(TRichEdit* REdit);
    FILE* __fastcall Open_Output_Field_Files(String ext, String *fname);
    void __fastcall PreSetup();
    void __fastcall Check_Valid_aber_Input_File(int AI);
    void __fastcall Check_Valid_Column_Data();
    void __fastcall Show_Output_AF_File(String fname);
    void __fastcall Show_Aber_Output_ResFile();
    void __fastcall List_ResFileNames();
    void __fastcall AppDeactivate(TObject *Sender);

    virtual __fastcall TOpticsAber(TComponent *Owner);
};
//----------------------------------------------------------------------------
extern TOpticsAber* OpticsAber;
extern int AI;
extern double pixel_scale, ratio_h, ratio_w;
//----------------------------------------------------------------------------
#endif
