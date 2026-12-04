# polling places

delta <- left_join(
  pp_total,
  s90b_public  |> 
    summarise(
      votes=sum(votes),
      .by=c("Division","polling_place_id","pp_nm")
      ),
  by=c("Division","polling_place_id","pp_nm")
) |> 
  mutate(delta = votes.x - votes.y)

delta |> arrange(desc(abs(delta)))

delta |> count(delta) |> mutate(p = n/sum(n))
