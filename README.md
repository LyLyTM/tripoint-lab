# tripoint-lab — Đếm điểm chính xác cho phương trình tam giác đầy đủ suy rộng và Markoff–Hurwitz trên trường hữu hạn

Mô phỏng chính xác bài báo M. Abdón, D. Oliveira, J. Capaverde,
M. Pérez, M. Privitelli, *Point estimates for generalized fully
triangular and Markoff-Hurwitz equations over finite fields*
([arXiv:2612.27711](https://arxiv.org/abs/2612.27711), nộp 17/12/2026).
Hai họ phương trình trên `F_q`:

- **Tam giác đầy đủ suy rộng**:
  `F = a_1 T_1 + ... + a_n T_n + a - b X_1 ... X_n` với
  `T_i = X_1^{d_{1i}} ... X_i^{d_{ii}}`, `d_{ji} >= 1`,
  `a_i, a != 0`. **Theorem 3.7**: dưới một trong bốn điều kiện
  (i)–(iv) (bậc `D = n`; locus kỳ dị; `gcd` các số mũ bằng 1 khi
  `b = 0`; đa diện Newton với hệ `lambda` của điều kiện (iv)),
  `|N(F) - q^{n-1}| <= (D-1)(D-2) q^{n-3/2} + 5 D^{13/3} q^{n-2}`.
- **Markoff–Hurwitz suy rộng**:
  `G = sum a_i X_i^{e_i} + a - b prod X_i^{w_i}`, liên hệ với họ
  trên qua **\*-tương đương toàn phần** (Mục 5): cùng vectơ hệ số
  và cùng hạt nhân của ma trận bậc tăng cường modulo `q-1` cho mọi
  cắt cụt, kéo theo `N*(F) = N*(G)` (số nghiệm mọi tọa độ khác 0).

## Mô hình

Mọi tính toán đều chính xác, thư viện chuẩn thuần: trường
`F_{p^r}` dựng từ đa thức bất khả quy tự tìm (kiểm Rabin), hai
oracle đếm độc lập (liệt kê `F_q^n` với tích từng phần dùng chung
tiền tố; đệ quy phân phối tổng từng phần), đếm đường chéo bằng
chập phân phối giá trị, hệ `lambda` của Theorem 3.7(iv) giải bằng
`Fraction`, kiểm \*-tương đương bằng liệt kê hạt nhân trên
`Z_{q-1}`, và dựng đối tác Markoff–Hurwitz theo Theorem 5.1
(giải `m_ij e_j = d_ij (mod q-1)`, thế ngược `U w = 1`).
Chỉ các cận (chứa `q^{n-3/2}`, `D^{13/3}`) là số thực.

## Phát hiện chính (benchmark 15 bảng)

- **Ví dụ 6.1–6.5 của bài báo tái lập tuyệt đối**: điều kiện
  (ii)/(iii)/(iv) bật/tắt đúng như bài báo phân tích (kể cả
  `lambda = (-1, 0, 1)` làm (iv) hỏng ở Ví dụ 6.2 và
  `lambda = (0, 0, 1/2)`, `(0, 0, 1/3)` ở Ví dụ 6.3/6.5);
  Ví dụ 6.4 cho `N(F) = 48`, `N(G) = 54`, `N* = 36` hai phía và
  ma trận `U` dựng lại đúng ma trận trong bài báo; Ví dụ 6.5 trên
  `F_4` cho `N(F) = 12`, `N(G) = 13`, `N* = 6`.
- **Ví dụ 6.1 có công thức đóng theo `q mod 8`**: với
  `F = X_1^4 + X_1^2 X_2^2 + X_1^2 X_2 X_3 + 1`, `N = (q+1)^2` khi
  `q ≡ 1 (mod 8)` (q = 17, 41) và `N = (q-1)^2` ở 11 số nguyên tố
  còn lại tới 47 — sai số chuẩn hoá `|N - q^2| / q^{3/2}` do đó
  chỉ cỡ `2/sqrt(q)`, nhỏ hơn thang `q^{3/2}` của Theorem 3.7
  một bậc.
- **Dấu sai số bị khóa bởi `q mod 4`**: với
  `F = X_1^2 + X_1 X_2^3 + X_1^2 X_2 X_3^2 + 1 - X_1 X_2 X_3`,
  `N - q^2 = +2` *chính xác* mọi nguyên tố `q ≡ 1 (mod 4)` tới 47
  (5, 13, 17, 29, 37, 41), và âm mọi `q ≡ 3 (mod 4)`
  (−5 tới −92). Trên trường mở rộng mẫu hình gãy: `F_49` cho
  sai số −47 dù `49 ≡ 1 (mod 4)`, trong khi `F_9`, `F_25`, `F_4`
  vẫn cho đúng +2.
- **Cận Theorem 3.7 lỏng khủng khiếp ở quy mô kiểm được**: tỉ lệ
  cận/`q^2` là 45,5 tại `(q, D) = (13, 3)`, 911 tại `(13, 6)`,
  5264 tại `(13, 9)`, và vẫn 12,3 tại `(1009, 6)`. Trong khi đó
  sai số chuẩn hoá thật trên lưới đầy đủ `n = 3`, số mũ `<= 3`,
  `b ∈ {0, 1}` chỉ có trung bình 0,33–0,51 và cực đại 2,86
  (q = 7, mọi số mũ bằng 3, `N = 102` so `q^2 = 49`). Cận chỉ bắt
  đầu có nội dung khi `q` lớn hơn `D^{26/3}` rất nhiều.
- **Điều kiện của Theorem 3.7 không đảm bảo tồn tại nghiệm ở q
  nhỏ**: quét toàn bộ `n = 3`, số mũ `<= 3`, mọi `a != 0`, mọi
  `b` tại q = 5 và q = 7 thấy `N = 0` trong 4/14580 và 9/30618
  trường hợp, và ví dụ đầu tiên cả hai phía đều *thỏa điều kiện
  (iv)* — cận tại đó lớn hơn `q^2` hàng chục lần nên không ép
  được `N > 0`.
- **Bao phủ điều kiện**: trên 8192 ma trận số mũ (n = 3, phần tử
  `<= 4`, q = 7, `b ∈ {0, 1}`), 3126 trường hợp (38%) không thỏa
  điều kiện nào; (iii) một mình chiếm 3949, (iv) một mình 962,
  (ii) gần như luôn đi kèm điều kiện khác (chỉ 47 lần đứng một
  mình), (i) chỉ xuất hiện 9 lần và luôn kèm (iii). Hệ `lambda`
  có mọi thành phần `>= 0` chỉ ở 1160/4096 ma trận (28%) trong
  khi `sum lambda <= 1` ở 3902/4096 (95%) — nút thắt của (iv) là
  tính không âm, không phải tổng.
- **Proposition 3.11 (n = 2) sắc hơn hẳn và điều kiện là cần**:
  trên lưới q = 11, 175 trường hợp thỏa điều kiện đều đúng cận,
  tỉ lệ `|N - q|/cận` cực đại 0,470. Bỏ điều kiện thì sụp ngay:
  `F = X_1^2 + X_1 X_2 + 1 - X_1 X_2 = X_1^2 + 1` (điều kiện hỏng
  vì `d_22 = 1`) cho `N = 0` hoặc `2q` theo `q mod 4`, tức
  `|N - q| = q` so với cận 3 — tỉ lệ vượt cận tăng tuyến tính
  theo q.
- **\*-tương đương giữ `N*` tuyệt đối nhưng gần như không bao giờ
  giữ `N`**: 160 cặp dựng ngược (q = 11, 13, 17, 19) đều có
  `N*(F) = N*(G)` chính xác, nhưng `N(F) = N(G)` xảy ra 0/160
  lần; `|N(F) - N(G)|` cực đại tới 2,46q, trung bình 9,8–31,3.
  Ngược lại, đối tác \*-tương đương cho một `F` ngẫu nhiên là
  hiếm: điều kiện số học của Remark 5.3 chỉ thỏa 1–5% cặp
  (ma trận số mũ, `e`) ngẫu nhiên.
- **Theorem 5.7 cho cận dùng được thật**: trong chế độ
  `q >= 4e^2`, `b = 0`, `F` \*-tương đương đường chéo bậc `e`,
  cận chỉ gấp 0,9–1,8 lần `q^2` và tỉ lệ sai số thật/cận cực đại
  0,015–0,121 — trái ngược hoàn toàn độ lỏng của Theorem 3.7,
  đúng tinh thần "cải thiện" mà bài báo tuyên bố cho Mục 5.
- **Cấu trúc mặt `x_1 = 0`**: mọi điểm có `x_1 = 0` đều cho
  `F = a`, nên histogram giá trị có một gai tại `a` cao ít nhất
  `q^{n-1}` (q = 13: giá trị 1 nhận 314/2197 điểm so trung bình
  169). Quét hằng số `a` trên toàn `F_q` cho trung bình `N(a)`
  đúng `q^{n-1}` tuyệt đối (mỗi `x` đóng góp đúng một `a`), với
  phương sai `≈ 10 q^2` tại n = 3 — và `a = 0` (ngoài giả thiết
  bài báo) là giá trị cực trị, nhận gần gấp đôi trung bình.
- **Markoff–Hurwitz cổ điển** `sum X_i^2 + 1 = prod X_i`: sai số
  chuẩn hoá vẫn cỡ 1 ở n = 3 (0,09–1,09) nhưng co lại rõ ở
  n = 4, 5 (xuống 0,001 tại n = 4, q = 17 với `N = 4912` so
  `q^3 = 4913`), phù hợp thang `q^{n-3/2}`.
- **Đẳng thức Proposition 3.9** `N* = N - sum (q-1)^{n-k-1} N_k`
  khớp chính xác mọi trường hợp kiểm tra, trong khi cận của nó
  lỏng tới 4 bậc độ lớn (tỉ lệ `<= 0,0002`); các ví dụ của bài
  báo đều trơn (0 điểm kỳ dị trên `F_q`).

## Chạy

```bash
python3 -m unittest discover -s tests   # 29 test
python3 benchmarks/bench_tripoint.py    # 15 bảng, ~50 giây
```

Thư viện chuẩn thuần, Python >= 3.10, không phụ thuộc ngoài.

## English summary

Exact simulation of Abdón–Oliveira–Capaverde–Pérez–Privitelli
(arXiv:2612.27711) on generalized fully triangular and
Markoff–Hurwitz equations over finite fields. Fields `F_{p^r}` are
built from self-found irreducible polynomials; point counts use
two independent exact oracles, the Newton-polytope lambda system
is solved over the rationals, and total *-equivalence is checked
by kernel enumeration over `Z_{q-1}` plus the Theorem 5.1
construction. Findings: the paper's Examples 6.1–6.5 reproduce
exactly; Example 6.1 has the closed form `N = (q±1)^2` governed
by `q mod 8`; a fixed triangular `F` has error exactly `+2` for
all primes `q ≡ 1 (mod 4)` up to 47 and negative error for
`q ≡ 3 (mod 4)`; the Theorem 3.7 bound exceeds `q^{n-1}` by
factors 12–5264 at every testable scale while true normalized
errors stay below 2.9, and its hypotheses do not force a zero at
small `q` (`N = 0` occurs with condition (iv) satisfied);
38% of small exponent matrices satisfy none of the four
conditions, with nonnegativity of lambda the bottleneck for
(iv); Proposition 3.11 is sharp-ish (max ratio 0.47) and its
hypotheses are essential (`X_1^2 + 1` violates the bound by a
factor growing with `q`); *-equivalence preserves `N*` exactly
but `N` in 0/160 constructed pairs (differences up to 2.46q),
and random triangular polynomials admit a *-partner only 1–5%
of the time; Theorem 5.7's bound, by contrast, is within a
factor 2 of `q^2` with true ratios at most 0.121.
