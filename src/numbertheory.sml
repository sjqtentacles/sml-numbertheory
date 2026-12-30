(* numbertheory.sml

   A number-theory toolkit on top of the vendored [sml-bigint].  The three
   heavy primitives -- the GCD, modular exponentiation, and Miller-Rabin
   primality -- are taken straight from [BigInt] ([gcd], [modpow],
   [isProbablePrime]); this module never re-implements them.  What it adds:

     - a strong Lucas test, on top of Miller-Rabin, for large candidates,
     - [sieve]      sieve of Eratosthenes over machine ints,
     - [factor]     trial division by small primes, then Pollard's rho,
     - [modInverse] extended Euclidean algorithm,
     - [crt]        Chinese Remainder Theorem (general, non-coprime),
     - [eulerPhi]   totient from the prime factorization, and
     - [jacobi]/[legendre]  the quadratic-residue symbols.

   Everything is pure and deterministic. *)

structure NumberTheory :> NUMBER_THEORY =
struct

  structure B = BigInt

  val zero = B.fromInt 0
  val one  = B.fromInt 1
  val two  = B.fromInt 2

  (* floored remainder/quotient; for a positive modulus the remainder is the
     least non-negative residue *)
  fun bmod (a, m) = #2 (B.divMod (a, m))
  fun bdiv (a, m) = #1 (B.divMod (a, m))
  fun beq (a, b) = B.compare (a, b) = EQUAL
  fun isZero x = beq (x, zero)
  fun isEven x = isZero (bmod (x, two))

  (* ---- sieve of Eratosthenes ---- *)

  fun sieve n =
    if n < 2 then []
    else
      let
        val a = Array.array (n + 1, true)
        val () = Array.update (a, 0, false)
        val () = Array.update (a, 1, false)
        fun mark i =
          if i > n div i then ()   (* i * i > n, without overflow *)
          else
            ( if Array.sub (a, i)
              then
                let
                  fun strike j =
                    ( Array.update (a, j, false)
                    ; if j > n - i then () else strike (j + i) )
                in strike (i * i) end
              else ()
            ; mark (i + 1) )
        val () = mark 2
        fun collect (i, acc) =
          if i < 2 then acc
          else collect (i - 1, if Array.sub (a, i) then i :: acc else acc)
      in collect (n, []) end

  (* ---- Jacobi symbol ---- *)

  val four  = B.fromInt 4
  val eight = B.fromInt 8

  fun jacobi (a, n) =
    if isEven n orelse B.compare (n, one) = LESS then raise Domain
    else
      let
        fun loop (a, n, t) =
          let val a = bmod (a, n)
          in
            if isZero a then (if beq (n, one) then t else 0)
            else
              let
                fun rem2 (a, t) =
                  if isEven a then
                    let
                      val t' =
                        case B.toInt (bmod (n, eight)) of
                            SOME 3 => ~t
                          | SOME 5 => ~t
                          | _ => t
                    in rem2 (bdiv (a, two), t') end
                  else (a, t)
                val (a, t) = rem2 (a, t)
                val t =
                  if B.toInt (bmod (a, four)) = SOME 3
                     andalso B.toInt (bmod (n, four)) = SOME 3
                  then ~t else t
              in loop (n, a, t) end
          end
      in loop (a, n, 1) end

  (* ---- primality ----

     BigInt's Miller-Rabin uses the fixed bases 2..37, which is a proof only
     below [mrLimit], the least composite that passes all twelve.  From there on
     a strong Lucas test (Selfridge's parameters) is required as well; together
     they contain the Baillie-PSW test, for which no composite is known to
     pass. *)

  val mrRounds = B.fromInt 12
  val mrLimit  = valOf (B.fromString "318665857834031151167461")

  (* [strongLucas n] for odd n > 1 that is not a perfect square *)
  fun strongLucas n =
    let
      (* first D in 5, ~7, 9, ~11, ... with (D/n) = ~1; NONE when some |D| < n
         shares a factor with n *)
      fun findD d =
        case jacobi (B.fromInt d, n) of
            ~1 => SOME d
          | 0 => if B.compare (B.fromInt (Int.abs d), n) = LESS then NONE
                 else findD (next d)
          | _ => findD (next d)
      and next d = if d > 0 then ~(d + 2) else ~d + 2
    in
      case findD 5 of
          NONE => false
        | SOME d =>
            let
              val bd = B.fromInt d
              val q  = B.fromInt ((1 - d) div 4)      (* P = 1, Q = (1-D)/4 *)
              fun md x = bmod (x, n)
              fun half x = bdiv (if isEven x then x else B.add (x, n), two)
              fun split (k, s) = if isEven k then split (bdiv (k, two), s + 1) else (k, s)
              val (k, s) = split (B.add (n, one), 0)  (* n + 1 = k * 2^s *)
              fun doubleV (v, qk) = md (B.sub (B.mul (v, v), B.mul (two, qk)))
              (* (U, V, Q^m) for the prefix m of k's bits, top bit first *)
              fun ladder (i, u, v, qk) =
                if i < 0 then (u, v, qk)
                else
                  let
                    val u2 = md (B.mul (u, v))
                    val v2 = doubleV (v, qk)
                    val q2 = md (B.mul (qk, qk))
                  in
                    if B.testBit (k, i)
                    then ladder (i - 1, half (md (B.add (u2, v2))),
                                 half (md (B.add (B.mul (bd, u2), v2))),
                                 md (B.mul (q2, q)))
                    else ladder (i - 1, u2, v2, q2)
                  end
              val (u, v, qk) = ladder (B.bitLength k - 2, one, one, md q)
              fun anyV (r, v, qk) =
                r > 0 andalso
                (isZero v orelse anyV (r - 1, doubleV (v, qk), md (B.mul (qk, qk))))
            in
              isZero u orelse anyV (s, v, qk)
            end
    end

  fun isSquare n = let val r = B.isqrt n in beq (B.mul (r, r), n) end

  fun isPrime n =
    B.isProbablePrime (n, mrRounds)
    andalso (B.compare (n, mrLimit) = LESS
             orelse (not (isSquare n) andalso strongLucas n))

  (* ---- Pollard's rho: a non-trivial divisor of a composite, odd, small-
     factor-free n.  Floyd cycle detection on f(x) = x^2 + c (mod n); retry
     with a fresh c when the run collapses onto n. ---- *)

  fun pollardRho n =
    let
      fun g (x, c) = bmod (B.add (B.mul (x, x), c), n)
      fun tryC c =
        let
          fun loop (x, y, d) =
            if beq (d, one) then
              let
                val x' = g (x, c)
                val y' = g (g (y, c), c)
                val d' = B.gcd (B.abs (B.sub (x', y')), n)
              in loop (x', y', d') end
            else d
          val d = loop (two, two, one)
        in
          if beq (d, n) then tryC (B.add (c, one)) else d
        end
    in tryC one end

  (* insertion sort of a BigInt list (ascending) *)
  fun insert (x, []) = [x]
    | insert (x, y :: ys) =
        if B.compare (x, y) <> GREATER then x :: y :: ys else y :: insert (x, ys)
  fun sortFactors xs = List.foldl insert [] xs

  (* ---- factorization ---- *)

  fun factor n =
    if B.compare (n, one) = LESS then raise Domain
    else if beq (n, one) then []
    else
      let
        (* strip every prime factor below the small-prime bound *)
        fun trial (m, [], acc) = (m, acc)
          | trial (m, p :: ps, acc) =
              let val pb = B.fromInt p
              in
                if B.compare (B.mul (pb, pb), m) = GREATER then (m, acc)
                else
                  let
                    fun strip (m, acc) =
                      if isZero (bmod (m, pb)) then strip (bdiv (m, pb), pb :: acc)
                      else (m, acc)
                    val (m', acc') = strip (m, acc)
                  in trial (m', ps, acc') end
              end
        val (rest, smallFactors) = trial (n, sieve 1000, [])
        (* split whatever remains with rho, testing primality at each step *)
        fun rho (m, acc) =
          if beq (m, one) then acc
          else if isPrime m then m :: acc
          else
            let val d = pollardRho m
            in rho (bdiv (m, d), rho (d, acc)) end
      in
        sortFactors (rho (rest, smallFactors))
      end

  (* ---- extended Euclid: returns (g, x, y) with a*x + b*y = g ---- *)

  fun egcd (a, b) =
    if isZero b then (a, one, zero)
    else
      let
        val (q, r) = B.divMod (a, b)
        val (g, x, y) = egcd (b, r)
      in (g, y, B.sub (x, B.mul (q, y))) end

  fun modInverse (a, m) =
    if isZero m then raise Domain
    else
      let
        val mm = B.abs m
        val (g, x, _) = egcd (bmod (a, mm), mm)
      in
        if beq (g, one) then SOME (bmod (x, mm)) else NONE
      end

  (* ---- Chinese Remainder Theorem (general; non-coprime moduli allowed) ---- *)

  fun crt pairs =
    let
      val () =
        List.app
          (fn (_, m) => if B.compare (m, one) = LESS then raise Domain else ())
          pairs
      (* combine x = r (mod M) with x = a (mod m) *)
      fun merge ((r, M), (a, m)) =
        let
          val g = B.gcd (M, m)
          val diff = B.sub (a, r)
        in
          if not (isZero (bmod (diff, g))) then NONE   (* inconsistent *)
          else
            let
              val lcm = B.mul (bdiv (M, g), m)
              val mg  = bdiv (m, g)
              val coef = bmod (bdiv (M, g), mg)
            in
              case modInverse (coef, mg) of
                  NONE => NONE
                | SOME inv =>
                    let
                      val t = bmod (B.mul (bdiv (diff, g), inv), mg)
                      val x = bmod (B.add (r, B.mul (M, t)), lcm)
                    in SOME (x, lcm) end
            end
        end
      fun loop (acc, []) = SOME acc
        | loop (acc, (a, m) :: rest) =
            (case merge (acc, (bmod (a, m), m)) of
                 NONE => NONE
               | SOME acc' => loop (acc', rest))
    in
      case pairs of
          [] => SOME zero
        | (a0, m0) :: rest =>
            (case loop ((bmod (a0, m0), m0), rest) of
                 NONE => NONE
               | SOME (x, _) => SOME x)
    end

  (* ---- Euler's totient from the factorization ---- *)

  fun eulerPhi n =
    if B.compare (n, one) = LESS then raise Domain
    else if beq (n, one) then one
    else
      let
        fun go ([], _, phi) = phi
          | go (p :: ps, prev, phi) =
              if (case prev of SOME q => beq (p, q) | NONE => false)
              then go (ps, SOME p, B.mul (phi, p))             (* repeated prime *)
              else go (ps, SOME p, B.mul (phi, B.sub (p, one)))(* new prime *)
      in go (factor n, NONE, one) end

  (* ---- Legendre symbol: the Jacobi symbol on a prime modulus ---- *)

  fun legendre (a, p) = jacobi (a, p)

  (* ---- Tonelli-Shanks: a square root of n modulo an odd prime p ---- *)

  fun tonelliShanks (n, p) =
    (* the search for a non-residue below need not end when p is composite *)
    if not (isPrime p) then raise Domain
    else
    let
      val a = bmod (n, p)
    in
      if beq (p, two) orelse isZero a then SOME a
      else
        let
          val pm1 = B.sub (p, one)
          (* Euler's criterion: a^((p-1)/2) is 1 for a residue, p-1 (= ~1) for
             a non-residue *)
          val euler = B.modpow (a, bdiv (pm1, two), p)
        in
          if beq (euler, pm1) then NONE
          else
            let
              (* p - 1 = q * 2^s with q odd *)
              fun split (q, s) =
                if isEven q then split (bdiv (q, two), B.add (s, one))
                else (q, s)
              val (q, s) = split (pm1, zero)
              (* smallest quadratic non-residue z (a witness for the 2-part) *)
              fun findZ z =
                if beq (B.modpow (z, bdiv (pm1, two), p), pm1) then z
                else findZ (B.add (z, one))
              val z = findZ two
              (* least i, 1 <= i < M, with t^(2^i) = 1; tt = t^(2^i) so far *)
              fun lowestOrder (tt, i) =
                if beq (tt, one) then i
                else lowestOrder (bmod (B.mul (tt, tt), p), B.add (i, one))
              fun loop (m, c, t, r) =
                if beq (t, one) then r
                else
                  let
                    val i  = lowestOrder (bmod (B.mul (t, t), p), one)
                    val b  = B.modpow (c, B.pow (two, B.sub (B.sub (m, i), one)), p)
                    val b2 = bmod (B.mul (b, b), p)
                  in
                    loop (i, b2, bmod (B.mul (t, b2), p), bmod (B.mul (r, b), p))
                  end
              val r0 = B.modpow (a, bdiv (B.add (q, one), two), p)
              val r  = loop (s, B.modpow (z, q, p), B.modpow (a, q, p), r0)
              (* canonicalize to the smaller of the two roots r and p - r *)
              val r' = B.sub (p, r)
            in
              SOME (if B.compare (r, r') = GREATER then r' else r)
            end
        end
    end

  (* ---- smallest primitive root modulo p ---- *)

  (* drop adjacent duplicates of an already-sorted list *)
  fun dedup [] = []
    | dedup [x] = [x]
    | dedup (x :: (rest as (y :: _))) =
        if beq (x, y) then dedup rest else x :: dedup rest

  fun primitiveRoot p =
    if B.compare (p, one) = LESS then raise Domain
    else if beq (p, one) then SOME one
    else
      let
        val phi = eulerPhi p
        val qs  = dedup (factor phi)            (* distinct primes dividing phi *)
        fun isGen g =
          beq (B.gcd (g, p), one)
          andalso
          List.all (fn q => not (beq (B.modpow (g, bdiv (phi, q), p), one))) qs
        fun search g =
          if B.compare (g, p) <> LESS then NONE  (* exhausted [1, p) *)
          else if isGen g then SOME g
          else search (B.add (g, one))
      in
        search one
      end

  (* ---- Moebius function from the prime factorization ---- *)

  fun moebius n =
    let
      fun go ([], _, sgn) = sgn
        | go (p :: ps, prev, sgn) =
            if (case prev of SOME q => beq (p, q) | NONE => false)
            then 0                              (* a repeated prime: not square-free *)
            else go (ps, SOME p, ~sgn)
    in
      go (factor n, NONE, 1)
    end

end
