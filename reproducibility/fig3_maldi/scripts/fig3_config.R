smlip_g6p_mask_params <- data.table::rbindlist(list(
  data.table::data.table(id = "AlbCre_set2", mode = "pos", seed = 88, mask = 70, min.dens = 0.15, min_size = 10),
  data.table::data.table(id = "AlbCre_set2", mode = "neg", seed = 94, mask = 80, min.dens = 0.2, min_size = 20),
  data.table::data.table(id = "Neg_set2", mode = "pos", seed = 90, mask = 70, min.dens = 0.1, min_size = 2),
  data.table::data.table(id = "Neg_set2", mode = "neg", seed = 98, mask = 80, min.dens = 0.1, min_size = 10),
  data.table::data.table(id = "Z1_set2", mode = "pos", seed = 94, mask = 70, min.dens = 0.1, min_size = 2),
  data.table::data.table(id = "Z1_set2", mode = "neg", seed = 99, mask = 98, min.dens = 0.1, min_size = 10),
  data.table::data.table(id = "Z3_set2", mode = "pos", seed = 85, mask = 80, min.dens = 0.08, min_size = 20),
  data.table::data.table(id = "Z3_set2", mode = "neg", seed = 99, mask = 80, min.dens = 0.1, min_size = 10)
))

glycogen_mask_params <- data.table::rbindlist(list(
  data.table::data.table(id = "AlbCre_set2_1", seed = 87),
  data.table::data.table(id = "AlbCre_set2_3", seed = 87),
  data.table::data.table(id = "Neg_Ctr_set2_1", seed = 87),
  data.table::data.table(id = "Neg_Ctr_set2_3", seed = 87),
  data.table::data.table(id = "Z1_set2_1", seed = 90),
  data.table::data.table(id = "Z1_set2_3", seed = 91),
  data.table::data.table(id = "Z3_set2_1", seed = 90),
  data.table::data.table(id = "Z3_set2_3", seed = 90)
))
