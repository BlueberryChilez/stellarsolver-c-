#pragma once

#include <algorithm>
#include <stdexcept>

namespace SSolver {

struct Rect
{
    int x;
    int y;
    int width;
    int height;

    // 默认构造函数
    Rect() : x(0), y(0), width(0), height(0) {}

    // 构造函数
    Rect(int x, int y, int width, int height)
        : x(x), y(y), width(width), height(height)
    {
        normalize();
    }

    // 拷贝构造函数
    Rect(const Rect& other)
        : x(other.x), y(other.y), width(other.width), height(other.height) {}

    // 赋值运算符
    Rect& operator=(const Rect& other)
    {
        if (this != &other) {
            x = other.x;
            y = other.y;
            width = other.width;
            height = other.height;
        }
        return *this;
    }

    // 比较运算符
    bool operator==(const Rect& other) const
    {
        return x == other.x && y == other.y &&
               width == other.width && height == other.height;
    }

    bool operator!=(const Rect& other) const
    {
        return !(*this == other);
    }

    // 获取 x 坐标
    int getX() const { return x; }

    // 获取 y 坐标
    int getY() const { return y; }

    // 获取宽度
    int getWidth() const { return width; }

    // 获取高度
    int getHeight() const { return height; }

    // 检查矩形是否有效
    bool isValid() const
    {
        return width > 0 && height > 0;
    }

    // 检查矩形是否为空
    bool isNull() const
    {
        return width == 0 && height == 0;
    }

    // 获取矩形的右边界
    int right() const { return x + width; }

    // 获取矩形的下边界
    int bottom() const { return y + height; }

    // 获取矩形的左上角点
    void topLeft(int& outX, int& outY) const
    {
        outX = x;
        outY = y;
    }

    // 获取矩形的右下角点
    void bottomRight(int& outX, int& outY) const
    {
        outX = x + width;
        outY = y + height;
    }

    // 设置矩形的 x 坐标
    void setX(int newX) { x = newX; }

    // 设置矩形的 y 坐标
    void setY(int newY) { y = newY; }

    // 设置矩形的宽度
    void setWidth(int newWidth) { width = newWidth; }

    // 设置矩形的高度
    void setHeight(int newHeight) { height = newHeight; }

    // 设置矩形的所有属性
    void setRect(int newX, int newY, int newWidth, int newHeight)
    {
        x = newX;
        y = newY;
        width = newWidth;
        height = newHeight;
        normalize();
    }

    void adjustToBoundary(int maxWidth, int maxHeight)
    {
        if (width < 0) {
            x = x + width;
            width = -width;
        }
        if (height < 0) {
            y = y + height;
            height = -height;
        }
        x = std::max<int>(0, x);
        y = std::max<int>(0, y);
        x = std::min<int>(maxWidth, x);
        y = std::min<int>(maxHeight, y);
    }

    void normalize()
    {
        if (width < 0) {
            x += width;
            width = -width;
        }
        if (height < 0) {
            y += height;
            height = -height;
        }
    }

    // 检查点是否在矩形内
    bool contains(int pointX, int pointY) const
    {
        return pointX >= x && pointX < x + width &&
               pointY >= y && pointY < y + height;
    }

    // 检查矩形是否与另一个矩形相交
    bool intersects(const Rect& other) const
    {
        return x < other.x + other.width &&
               x + width > other.x &&
               y < other.y + other.height &&
               y + height > other.y;
    }

    // 获取与另一个矩形的交集
    Rect intersected(const Rect& other) const
    {
        if (!intersects(other)) {
            return Rect();
        }

        int newX = std::max<int>(x, other.x);
        int newY = std::max<int>(y, other.y);
        int newWidth = std::min<int>(x + width, other.x + other.width) - newX;
        int newHeight = std::min<int>(y + height, other.y + other.height) - newY;

        return Rect(newX, newY, newWidth, newHeight);
    }

    // 获取包含两个矩形的最小矩形
    Rect united(const Rect& other) const
    {
        int newX = std::min<int>(x, other.x);
        int newY = std::min<int>(y, other.y);
        int newWidth = std::max<int>(x + width, other.x + other.width) - newX;
        int newHeight = std::max<int>(y + height, other.y + other.height) - newY;

        return Rect(newX, newY, newWidth, newHeight);
    }
};

} // namespace SSolver
