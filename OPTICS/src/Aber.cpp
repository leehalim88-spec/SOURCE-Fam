//---------------------------------------------------------------------
#include <vcl.h>
#pragma hdrstop
//---------------------------------------------------------------------
USEFORM("AberMain.cpp", OpticsAber);
USEFORM("ChildWin.cpp", MDIChild);
USERES("Aber.res");
USEFORM("about.cpp", AboutBox);
USEUNIT("AberIO.cpp");
USEUNIT("EleLens.cpp");
USEUNIT("MagLens.cpp");
USEUNIT("AberCOM.cpp");
USEUNIT("AberGRA.cpp");
USEFORM("AberPlot.cpp", Plot);
USEFORM("FocusList.cpp", FocusData);
USEUNIT("Deflector.cpp");
USEFORM("AberIcs.cpp", AberIcsTable);
USEUNIT("FieldCOM.cpp");
//---------------------------------------------------------------------------
WINAPI WinMain(HINSTANCE, HINSTANCE, LPSTR, int)
{
	Application->Initialize();
	Application->CreateForm(__classid(TOpticsAber), &OpticsAber);
        Application->CreateForm(__classid(TAboutBox), &AboutBox);
        Application->Run();

	return 0;
}
//---------------------------------------------------------------------
