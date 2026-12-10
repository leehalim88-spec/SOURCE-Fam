//---------------------------------------------------------------------------
#ifndef FieldBIOH
#define FieldBIOH
//---------------------------------------------------------------------------

void Compute_Pure_Coil_Defl_Field();
void Read_BIO_data(int *num_coil);
void Set_za();
void Evaluate_Each_Coil(int n);
void Write_Out_Axial_Def_Field_Function
     (AxialFieldFunction AF[], int num_subele, double capp);

//---------------------------------------------------------------------------
#endif
