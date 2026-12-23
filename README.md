# irrprime-lab

Kiểm chứng chính xác nguyên tố bất quy tắc (irregular primes) theo
hướng của bài "An elementary lower bound for the counting function
of irregular primes" của Li Lai (arXiv:2612.34807, nộp 21/12/2026).
Chỉ đọc abstract nên đây là tái dựng tường minh các nguyên liệu mà
abstract nêu — tiêu chuẩn Kummer, tích Euler của zeta, công thức
Euler cho zeta chẵn, định lý von Staudt–Clausen, ước lượng
Chebyshev, đếm kép — ở quy mô hữu hạn, không phải tái lập chứng
minh hai trang của tác giả. Số Bernoulli tính bằng `Fraction` chính
xác, đối chứng bằng một oracle độc lập: nghịch đảo chuỗi lũy thừa
x/(e^x−1) modulo p. Thư viện chuẩn thuần, không phụ thuộc ngoài.

Bài báo công bố (chưa tái lập ở đây): I(x) ≥ (1−o(1))·log x·
logloglog x/(loglog x)², cải thiện kết quả 2015 của
Luca–Pizarro-Madariaga–Pomerance. Lab này hỏi: ở quy mô tính được,
I(x) thật nằm ở đâu so với hình dạng cận dưới đó và so với heuristic
Poisson cổ điển?

## Phát hiện chính (benchmark 8 bảng, test 20 ca)

- **Census chính xác tới 1000: I(1000) = 64/168 nguyên tố (38,1%),
  81 cặp bất quy tắc.** I(100)=3 (37, 59, 67), I(500)=28/95 (29,5%),
  tỉ lệ leo dần về mốc heuristic 1−e^(−1/2) ≈ 39,35%: mỗi nguyên tố
  p có (p−3)/2 ô chẵn k, mỗi ô trúng với xác suất ~1/p, nên chỉ số
  bất quy tắc i(p) ~ Poisson(1/2). Phân phối đo được khớp Poisson
  đáng kinh ngạc ở quy mô này: i=0/1/2/3 là 104/50/11/3 so kỳ vọng
  101,9/50,9/12,7/2,1; trung bình i(p) = 0,482 so 0,5. Chỉ số tối đa
  là 3 (491, 617, 647).
- **Hình dạng cận dưới yếu hơn thực tế nhiều bậc độ lớn ở mọi x khả
  thi.** shape(x) = log x·logloglog x/(loglog x)² chỉ bằng 0,836 tại
  x=100, 1,122 tại 500, 1,219 tại 1000 — trong khi I thật gấp
  3,6×, 25×, 52,5× các số đó. Muốn shape tự nó đạt 2 phải x ≈ 10^6,3;
  đạt 10 phải x ≈ 10^68,6; đạt 50 phải x ≈ 10^567,3 — mà tại các x
  đó heuristic đã dự đoán I(x) lớn hơn shape khoảng 10^64 lần.
  Cận dưới là một khẳng định tiệm cận thuần tuý: nó thắng các cận
  trước ở tốc độ tăng, nhưng không nói gì hữu ích ở quy mô tính
  được, và hằng số o(1) chưa biết khiến nó không kiểm chứng được
  bằng census hữu hạn.
- **Đếm kép khớp tuyệt đối, và cấu trúc theo k thưa.** Σ_p i(p) =
  Σ_k #{p ≤ 1000 : p | tử số B_k, p ≥ k+3} = 81 đúng từng đơn vị.
  Chỉ 69/499 ô k chẵn xuất hiện trong cặp nào đó; 12 giá trị k được
  hai nguyên tố chia sẻ (k=20, 22, 32, 84, 100, …). Cặp có k nhỏ
  nhất là (691, 12) — vì tử số B_12 = 691; mọi k < 12 tử số bằng 1
  hoặc nguyên tố nhỏ ≤ k+2 nên không thể tạo cặp.
- **Tử số B_k: nguyên tố lớn xuất hiện sớm, phân tích cạn nhanh.**
  k ≤ 38 (trừ k=40 trở đi) tử số phân tích trọn bằng chia thử +
  Miller–Rabin: B_36 và B_42 có tử số là chính một nguyên tố
  (20 và 22 chữ số), B_20 = 283·617 cho ngay hai cặp, B_32 chứa 37
  và 683. Từ k=40, phần dư hợp số 21–39 chữ số không phân tích được
  bằng chia thử tới 10^5 — đúng chỗ mà việc "đếm theo k" trong
  chứng minh phải đi đường vòng qua zeta/Chebyshev thay vì phân
  tích trực tiếp. Thừa số nguyên tố nhỏ kiểu 5, 7, 11, 13, 17, 19,
  23 ở k=10, 14, 22, 26, 34, 38, 46 không bao giờ tạo cặp vì
  p ≤ k+2.
- **Hai oracle độc lập khớp tuyệt đối.** Bernoulli `Fraction` chính
  xác (tử số B_1000 có 1.779 chữ số) và nghịch đảo chuỗi mod p cho
  cùng verdict bất quy tắc trên cả 168 nguyên tố ≤ 1000, 0 bất đồng.
  Mẫu số B_k khớp von Staudt–Clausen mọi k chẵn ≤ 300; đồng dư
  Kummer thấy trực tiếp: 37 chia hết tử số cả B_32 lẫn B_68
  (68 = 32 + 36).
- **Nguyên liệu chứng minh ở dạng hữu hạn hội tụ chậm.** θ(x)/x =
  0,837 tại 100, 0,956 tại 1000, 0,990 tại 10000; ψ(x)/x vượt 1
  ngay tại 10000 (1,0013). Tích Euler ∏_{p≤x}(1−p⁻²)⁻¹ tiến về
  π²/6 với sai số tương đối 1,8×10⁻³ tại x=100, 9,8×10⁻⁶ tại
  10000. Hệ số hữu tỉ chính xác của ζ(2n)/π^(2n) là 1/6, 1/90,
  1/945, 1/9450 cho n=1..4.
- **Vị trí trúng trong dải k gần như đều.** Tỉ số k/(p−1) của 81 cặp
  có trung bình 0,491, phân bố theo ngũ phân vị 17/20/14/13/17 —
  không có vùng k ưu ái rõ rệt ở quy mô này. Khoảng trống lớn nhất
  giữa hai nguyên tố bất quy tắc liên tiếp ≤ 1000 là 157 → 233
  (76 đơn vị, chuỗi 13 nguyên tố chính quy liên tiếp theo thứ tự
  nguyên tố).

## Cách chạy

```bash
python3 -m unittest discover -s tests   # 20 test
python3 -m benchmarks.bench             # 8 bảng, ~11 giây
```

## Cấu trúc

- `irrprime/core.py` — Bernoulli chính xác + mod p, cặp bất quy tắc
  hai oracle, von Staudt–Clausen, phân tích tử số, θ/ψ, tích Euler,
  hình dạng cận dưới và nghiệm của nó, heuristic Poisson.
- `tests/test_irrprime.py` — giá trị Bernoulli đã biết, census
  I(100/200/500), đối chiếu hai oracle, đếm kép, đồng dư Kummer,
  hệ số zeta chẵn, hình dạng cận.
- `benchmarks/bench.py` — 8 bảng xác định (không phụ thuộc thời
  gian chạy).

## English summary

Exact-arithmetic lab for irregular primes, motivated by Li Lai's
arXiv:2612.34807 lower bound I(x) >= (1-o(1)) log x logloglog x /
(loglog x)^2 (abstract only; the proof is not reproduced).
Bernoulli numbers as exact Fractions plus an independent mod-p
power-series oracle agree on all 168 primes <= 1000: I(1000) = 64
(38.1%, vs the Poisson heuristic 1-exp(-1/2) = 39.35%), 81 irregular
pairs, index distribution 104/50/11/3 against Poisson(1/2)
expectations 101.9/50.9/12.7/2.1. The bound's shape is 1.219 at
x=1000 against a true I of 64, and needs x ~ 10^68.6 merely to reach
10, so it is a purely asymptotic statement with no finite-x content
at computable scales. Double counting sum_p i(p) = sum_k #{p | num
B_k} holds exactly (81 = 81); numerator factorisation by trial
division already stalls at k=40, which is where the proof's
zeta/Chebyshev detour becomes necessary. Pure standard library.
