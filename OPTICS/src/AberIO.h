//----------------------------------------------------------------------------
#ifndef AberIOH
#define AberIOH

#include <iostream>
#include <string>
#include "ChildWin.h"

using namespace std;

//---------------------------------------------------------------------------
void Set_Valid_Keywords();
void Read_Aber_Input_Data();
void Initialize_Focus_Data();
void Read_Electrode_Potentials();
int  Find_Valid_Aber_Keyword(String line);
void Set_Dependent_Potentials();
void Check_Aber_Required_Keywords();
int  Find_Line (String key_word);
void Check_Aber_Common_Keywords();
void Highlight_Error_Line(TRichEdit* RichEdit1, int k);
void Sort_Out_Input_Lines(TRichEdit* RichEdit1, int k);
void Read_Output_Mode(String keyword, String* InData);
int  Read_Focus_Data(String keyword, String* InData);
int  Set_Substrings(String DataString, String InDataS[]);
int  Check_Valid_Data(String InDataS);
void Check_Focus_Data ();
int  Get_Element_Number(String keyword, String InDataS[]);
void Set_Magnetic_Lens_Links();

void Open_Aber_Output_Files();
void Write_Out_Aber_Input_Data();
void Write_Out_1st_Order_Properties();
void Write_Out_Aber_Log_Data();

void Write_Out_Primary_AB_At_Corner_Of_Image_Plane ();
void Write_Out_3rd_Order_SP_And_CO (int m, int s, int t, int b);
void Write_Out_3rd_Order_FC (int m, int s, int t, int b);
void Write_Out_3rd_Order_AS (int m, int s, int t, int b);
void Write_Out_3rd_Order_DIS (int m, int s, int t, int b);
void Write_Out_1st_Order_Chro_AB (int m, int s, int t, int b);

void Write_Out_3rd_Order_AB_Coefs();
void Print_Out_Heading_of_3rd_Order_AB_Coefs();
void Set_Function_Dependence ();
void Print_Out_3rd_Order_Sp_and_Co_Coefs(int m, int s, int t, int b);
void Print_Out_3rd_Order_FC_Coefs(int m, int s, int t, int b);
void Print_Out_3rd_Order_AS_Coefs(int m, int s, int t, int b);
void Print_Out_3rd_Order_Dis_Coefs(int m, int s, int t, int b);
void Print_Out_1st_Order_Chro_AB_Coefs(int m, int s, int t, int b);
void Write_Out_a_3rd_Order_AB_Coef(int k1, int k2, int k3, int kt);
void Set_Sub_Headings_of_3rd_Order_AB_Coefs
     (int k1, int k2, int k3, int kt);
void Write_Out_a_1st_Order_Chro_AB_Coef(int k1);

void Read_Data_From_ResFile();
int  Set_AB_Dependence(String FD);

void Initialize_AberIO_Memory();
void Free_AberIO_Memory();

int  Set_Substrings(string DataString, string InDataS[]);
int  Check_Valid_Data(string InDataS);
//---------------------------------------------------------------------------
#endif
