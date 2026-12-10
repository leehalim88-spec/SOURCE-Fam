//---------------------------------------------------------------------------
#ifndef EleLensH
#define EleLensH

class EleLens {

    public:

        EleLens();
        ~EleLens();
        
        void    Read_Ele_Lens_Data(int i, String line);
        int     Set_Real_Potentials
                (String InDataS, double* vpot, int* evar,
                double* vratio, String *vlink);
        void    Read_unitV(int i);
        void    Check_Real_V_At_Ends (int n);
        int     Check_Ele_Lenses_Overlap(double z_overlap, int ID);
        void    Set_Unit_Potential_At_Overlap_Point
                (int n_unit, double z_unit[], double v_unit[],
                double z_overlap, double *v_overlap);
        void    Set_Field_Range_Of_Ele_Lens (double* z1, double* z2);
        void    Set_unitV_To_Position
                (int k, double z0[], double v0[]);

        String  Get_FileName();
        String  Get_Title();
        double  Get_zlv();
        double  Get_scalv();
        int     Get_nelec();
        String  Get_vname(int i);
        String  Get_vlink(int i);
        double  Get_vele(int i);
        double  Get_vele_ini(int i);
        double  Get_vratio(int i);
        int     Get_elvar(int i);
        int     Get_nv();
        void    Set_FileName(String fname);
        void    Set_zlv(double zp);
        void    Set_scalv(double sv);
        void    Set_nelec(int nel);
        void    Set_vele (int k, double ve);
        void    Set_elvar (int k, int var);

    private:

        String  FileName, Title;
        double  zlv, scalv;
        int     nelec;

        String *vname, *vlink;
        double *vele, *vele_ini, *vratio;
        int*    elvar;

        double* zv;
        double* unitV[51];
        int     nv;
};
//---------------------------------------------------------------------------
#endif

