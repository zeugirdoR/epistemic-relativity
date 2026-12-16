// Un-Handicapped Greedy+FRAIG (ABC) 15-Repressor Baseline (UNASSIGNABLE > 12)
// Truth Table: 0xF601 (16-bit vector over {in_d, in_c, in_b, in_a})
// Total Repressor Gates: 15 (Eco1C1G1T1 Max Capacity = 12)
module cello_0xF601_fraig_15gate(
  output yfp_f601,
  input in_a, input in_b, input in_c, input in_d
);
  wire g0, g1, g2, g3, g4, g5, g6, g7, g8, g9, g10, g11, g12, g13, g14;

  nor g_rep_00 (g0, in_a, in_b);
  not g_rep_01 (g1, in_d);
  nor g_rep_02 (g2, in_b, in_c);
  nor g_rep_03 (g3, g1, g2);
  nor g_rep_04 (g4, g1, g3);
  nor g_rep_05 (g5, g0, g4);
  nor g_rep_06 (g6, in_c, in_d);
  nor g_rep_07 (g7, g0, g6);
  nor g_rep_08 (g8, g6, g7);
  nor g_rep_09 (g9, g5, g8);
  nor g_rep_10 (g10, in_a, g0);
  nor g_rep_11 (g11, in_c, g10);
  nor g_rep_12 (g12, g1, g11);
  nor g_rep_13 (g13, g9, g12);
  not g_rep_14 (g14, g13);

  assign yfp_f601 = g14;
endmodule
