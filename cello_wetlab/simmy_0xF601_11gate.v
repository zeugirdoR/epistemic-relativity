// Simmy + TOI Droplet 11-Repressor Living E. coli Circuit
// Truth Table: 0xF601 (16-bit vector over {in_d, in_c, in_b, in_a})
// Total Repressor Gates: 11 (Eco1C1G1T1 Max Capacity = 12)
module cello_0xF601_simmy_11gate(
  output yfp_f601,
  input in_a, input in_b, input in_c, input in_d
);
  wire g0, g1, g2, g3, g4, g5, g6, g7, g8, g9, g10;

  nor g_rep_00 (g0, in_b, in_c);
  nor g_rep_01 (g1, in_a, g0);
  nor g_rep_02 (g2, in_a, g1);
  nor g_rep_03 (g3, in_d, g2);
  nor g_rep_04 (g4, in_c, g0);
  not g_rep_05 (g5, g4);
  nor g_rep_06 (g6, g1, g5);
  nor g_rep_07 (g7, g2, g6);
  not g_rep_08 (g8, in_d);
  nor g_rep_09 (g9, g7, g8);
  nor g_rep_10 (g10, g3, g9);

  assign yfp_f601 = g10;
endmodule
