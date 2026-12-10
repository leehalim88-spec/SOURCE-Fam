//---------------------------------------------------------------------
#include <vcl.h>
#include "OpticsSplash.h"
#include "GUI_Security.h"
#pragma hdrstop
//---------------------------------------------------------------------
USEFORM("AberMain.cpp", OpticsAber);
USEFORM("ChildWin.cpp", MDIChild);
USERES("Optics.res");
USEFORM("about.cpp", AboutBox);
USEUNIT("AberIO.cpp");
USEUNIT("EleLens.cpp");
USEUNIT("MagLens.cpp");
USEUNIT("AberCOM.cpp");
USEUNIT("AberGRA.cpp");
USEUNIT("Deflector.cpp");
USEUNIT("FieldFEM.cpp");
USEUNIT("FieldBIO.cpp");
USEUNIT("FieldCDM.cpp");
USEFORM("OpticsSplash.cpp", MEBS_Optics);
USEUNIT("DynaForm.cpp");
USEUNIT("DynaEDForm.cpp");
USEUNIT("potCOM.cpp");
USEUNIT("IntImage.cpp");
USEFORM("Display.cpp", DisplayForm);
USEFORM("InputEdit.cpp", EditForm);
USEFORM("PlotIcs.cpp", IcsForm);
USEFORM("ResetPic.cpp", ResetPicture);
USEFORM("AberBatch.cpp", AberBatch_Form);
USEFORM("Unit_Overall.cpp", UnitOverall_Form);
USEFORM("FeildBatch.cpp", FieldBatch_Form);
USEUNIT("GUIPlot.cpp");
USEUNIT("cpwin95.cpp");
USEUNIT("CPEPS.CPP");
USEUNIT("CPHPGL.CPP");
USEUNIT("CPPLOT.CPP");
USEUNIT("GUI_Security_Dummy.cpp");
USEFORM("FC_Process.cpp", FCP_Form);
//---------------------------------------------------------------------------
WINAPI WinMain(HINSTANCE, HINSTANCE, LPSTR, int)
{
    try
    {
      security_check(24);


      Application->Initialize();

      MEBS_Optics = new TMEBS_Optics(Application);

      MEBS_Optics->Show();
      MEBS_Optics->Update();

      Application->Title = "OPTICS GUI Version 2";
                 Application->CreateForm(__classid(TOpticsAber), &OpticsAber);
                 Application->CreateForm(__classid(TAboutBox), &AboutBox);
                 Application->CreateForm(__classid(TDisplayForm), &DisplayForm);
                 Application->CreateForm(__classid(TEditForm), &EditForm);
                 Application->CreateForm(__classid(TIcsForm), &IcsForm);
                 Application->CreateForm(__classid(TResetPicture), &ResetPicture);
                 Application->CreateForm(__classid(TAberBatch_Form), &AberBatch_Form);
                 Application->CreateForm(__classid(TUnitOverall_Form), &UnitOverall_Form);
                 Application->CreateForm(__classid(TFieldBatch_Form), &FieldBatch_Form);
                 Application->CreateForm(__classid(TFCP_Form), &FCP_Form);
                 Application->Run();
     }
     catch (Exception &E)
     {
             ShowMessage(AnsiString(E.ClassName())+ E.Message);
     }


      return 0;
}
//---------------------------------------------------------------------
