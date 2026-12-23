# coinrace-lab

Đua chu trình bằng đồng xu độc lập: hai người tung hai đồng xu độc lập
cùng độ lệch `p = P(1)`, mỗi người chờ một từ nhị phân tự chọn. Ai xong
trước thì thắng; xong cùng vòng là hoà. Câu hỏi: thứ tự "thắng" có thể
tạo chu trình (A thắng B, B thắng C, C thắng A) không, và từ phải dài
bao nhiêu?

Điểm xuất phát là abstract của Søren Riis, *Which coins admit cyclic
races?* (arXiv:2612.33153, nộp 20/12/2026): độ dài chung tối thiểu cho
chu trình 3–6 hồ sơ lần lượt là 16, 22, 28, 32. Repo này **chỉ đọc
abstract**, nên tự tái dựng tường minh toàn bộ máy móc: hồ sơ (profile)
của từ, phân phối thời gian chờ, xác suất đua chính xác, và tích phân
Fourier cho biên đua khi trung bình chờ khổng lồ. Thư viện chuẩn thuần,
không phụ thuộc ngoài.

## Khái niệm

- **Hồ sơ** của một từ: với mỗi tiền tố đồng thời là hậu tố (border),
  ghi `(độ dài, số bit 1)`. Phân phối thời gian chờ chỉ phụ thuộc hồ sơ
  — kiểm chứng chính xác bằng `Fraction` cho mọi từ dài ≤ 7.
- **Trung bình chờ** `E[T] = Σ 1/P(tiền tố border)`, đối chiếu hệ phương
  trình first-step của automaton tiền tố.
- **Biên đua** `D(u,v) = P(T_u < T_v) − P(T_v < T_u)`. Ba cách tính:
  hệ tuyến tính automaton tích (chính xác với `Fraction`, float kèm
  residual), chập phân phối, và tích phân Fourier của hàm sinh
  Guibas–Odlyzko `α(z) = z^n / (z^n + (1−z)A(z))` trên lưới log-θ.
  Cách thứ ba là cách duy nhất còn đúng khi `E[T]` ~ 10^10.

## Phát hiện chính (benchmark 8 bảng, ~85 giây)

- **Số hồ sơ** theo độ dài n=2..14: 3, 6, 10, 18, 27, 42, 62, 94, 128,
  180, 242, 338, 440 — ít hơn nhiều so với 2^n từ; lớp hồ sơ lớn nhất ở
  n=14 chứa 1.008 từ. Riêng n=16, 8 bit 1 có 93 hồ sơ.
- **Không chu trình 3 ở độ dài bằng nhau** trong census n=6..12 tại
  p = 0,5/0,3/0,2, và không chu trình khi trộn độ dài 2..8 tại
  p = 0,1..0,5 — nhất quán với cận tối thiểu 16 của bài báo.
- **Thứ tự thắng thường trùng thứ tự trung bình, nhưng không luôn**:
  ở p=0,5 và p=0,3 không có cặp lệch nào (n≤12); ở p=0,2 lệch xuất
  hiện từ n=8. Ví dụ n=10, p=0,2: `0000000000` (trung bình 41,57) vẫn
  thắng `0000000100` (trung bình 40,07) với biên D=+0,020 — hình dạng
  phân phối thắng trung bình. Trộn độ dài thì lệch phổ biến hơn nhiều
  (22–28 cặp ở p=0,3–0,4, độ dài 2..8) nhưng vẫn không tạo chu trình.
- **Đảo thứ tự theo độ lệch**: n=6 có đúng 7 cặp cùng số bit 1 mà dấu
  của D đổi theo p; vài cặp hoà đúng tại p=0,5 (cùng tập độ dài border)
  rồi tách ra hai phía.
- **Bẫy số học**: bộ ba từ dài 16, 10 bit 1 tại p=0,1 có
  `E[T] ≈ 1,88×10^10`. Giải hệ automaton tích bằng float cho residual
  ~10^−15 trông hoàn hảo, nhưng D sai tới 1,7×10^−9 — lớn hơn biên
  thật 3,6×10^−10; một lần giải bằng numpy trước đó còn lật dấu hai
  cạnh và "tìm thấy" chu trình giả. Tích phân Fourier lưới log cho
  D đúng tới ~10^−15 ở ca kiểm chứng được bằng số học chính xác, và
  cho thấy thứ tự thật là bắc cầu.
- **Gần chu trình nhất tại n=16**: quét 93 hồ sơ 8-bit-1 theo lưới độ
  lệch, biên chuẩn hoá `D·E[T]` của bộ ba tốt nhất vẫn âm (khoảng
  −0,10 trên lưới mịn trong lúc khám phá) — chu trình 16 bit của bài
  báo, nếu có, nằm ở vùng độ lệch hẹp/cực đoan mà lưới quét này chưa
  chạm tới. Đây là giới hạn đã biết của bản v0.1.0, không phải phản ví
  dụ.

## Chạy

```bash
python3 -m unittest discover -s tests   # 17 test
python3 -m benchmarks.bench             # 8 bảng, ~85 giây
```

## English summary

Independent-coin word races: two players toss separate coins with the
same bias, each waiting for a chosen binary word. A word's waiting-time
distribution depends only on its border profile (length and ones-count
of each prefix that is also a suffix). This lab reconstructs the profile
machinery from the abstract of arXiv:2612.33153 with exact rational
arithmetic, censuses profiles up to length 14, finds no 3-cycles at
equal length up to n=12 or mixed lengths 2..8, exhibits mean-order
deviations (a larger-mean word can still win) and same-ones bias flips,
and shows that float linear solves silently break when mean waiting
times reach ~10^10 while a log-grid Fourier integral of the
Guibas–Odlyzko generating function stays accurate.

## Giấy phép

MIT.
